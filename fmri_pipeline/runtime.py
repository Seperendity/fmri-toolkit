"""Shared runtime controls for batch scheduling and managed commands."""

from __future__ import annotations

import fcntl
import hashlib
import json
import os
import queue
import socket
import tempfile
import threading
from contextlib import AbstractContextManager
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence, Tuple, Union


GIB = float(1024 ** 3)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def canonical_json_hash(payload: object) -> str:
    encoded = json.dumps(
        payload,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def file_sha256(path: Union[Path, str]) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_write_json(path: Union[Path, str], payload: object) -> Path:
    """Durably replace a JSON document without exposing a partial file."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=str(destination.parent),
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            json.dump(
                payload,
                handle,
                indent=2,
                ensure_ascii=False,
                sort_keys=True,
            )
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(str(temporary), str(destination))
        directory_fd = os.open(str(destination.parent), os.O_RDONLY)
        try:
            os.fsync(directory_fd)
        finally:
            os.close(directory_fd)
    finally:
        if temporary.exists():
            temporary.unlink()
    return destination


def atomic_write_text_if_changed(
    path: Union[Path, str], content: str, *, encoding: str = "utf-8"
) -> bool:
    """Atomically replace text only when its encoded contents changed."""
    destination = Path(path)
    encoded = content.encode(encoding)
    if destination.is_file() and destination.read_bytes() == encoded:
        return False
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=str(destination.parent),
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(encoded)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(str(temporary), str(destination))
        directory_fd = os.open(str(destination.parent), os.O_RDONLY)
        try:
            os.fsync(directory_fd)
        finally:
            os.close(directory_fd)
    finally:
        if temporary.exists():
            temporary.unlink()
    return True


class CancellationError(RuntimeError):
    """Raised when coordinator shutdown cancels pending or running work."""


class CancellationToken:
    def __init__(self) -> None:
        self._event = threading.Event()
        self._lock = threading.Lock()
        self._reason: Optional[str] = None

    @property
    def cancelled(self) -> bool:
        return self._event.is_set()

    @property
    def reason(self) -> Optional[str]:
        with self._lock:
            return self._reason

    def cancel(self, reason: str = "cancelled") -> None:
        with self._lock:
            if self._reason is None:
                self._reason = reason
        self._event.set()

    def check(self) -> None:
        if self.cancelled:
            raise CancellationError(self.reason or "cancelled")

    def wait(self, timeout: Optional[float] = None) -> bool:
        return self._event.wait(timeout)


@dataclass(frozen=True)
class SystemResources:
    logical_cpus: int
    affinity_cpus: int
    host_memory_gb: float
    host_available_memory_gb: float
    cgroup_memory_limit_gb: Optional[float]
    cgroup_memory_current_gb: Optional[float]
    effective_available_memory_gb: float


def _read_number(path: Path) -> Optional[int]:
    try:
        text = path.read_text(encoding="utf-8").strip()
    except OSError:
        return None
    if not text or text == "max":
        return None
    try:
        return int(text)
    except ValueError:
        return None


def _host_memory() -> Tuple[int, int]:
    values: Dict[str, int] = {}
    try:
        lines = Path("/proc/meminfo").read_text(encoding="utf-8").splitlines()
    except OSError:
        return 0, 0
    for line in lines:
        name, separator, remainder = line.partition(":")
        if not separator:
            continue
        tokens = remainder.strip().split()
        if tokens and tokens[0].isdigit():
            values[name] = int(tokens[0]) * 1024
    return values.get("MemTotal", 0), values.get("MemAvailable", 0)


def _current_cgroup_v2() -> Path:
    try:
        lines = Path("/proc/self/cgroup").read_text(encoding="utf-8").splitlines()
    except OSError:
        return Path("/sys/fs/cgroup")
    for line in lines:
        fields = line.split(":", 2)
        if len(fields) == 3 and fields[0] == "0":
            return Path("/sys/fs/cgroup") / fields[2].lstrip("/")
    return Path("/sys/fs/cgroup")


def _cgroup_memory() -> Tuple[Optional[int], Optional[int]]:
    root = _current_cgroup_v2()
    limit = _read_number(root / "memory.max")
    current = _read_number(root / "memory.current")
    if limit is not None or current is not None:
        return limit, current

    v1_root = Path("/sys/fs/cgroup/memory")
    return (
        _read_number(v1_root / "memory.limit_in_bytes"),
        _read_number(v1_root / "memory.usage_in_bytes"),
    )


def discover_system_resources() -> SystemResources:
    logical = int(os.cpu_count() or 1)
    try:
        affinity = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        affinity = logical
    total, available = _host_memory()
    cgroup_limit, cgroup_current = _cgroup_memory()
    effective_available = available
    if cgroup_limit is not None:
        remaining = max(0, cgroup_limit - int(cgroup_current or 0))
        effective_available = min(effective_available or remaining, remaining)
    return SystemResources(
        logical_cpus=logical,
        affinity_cpus=max(1, affinity),
        host_memory_gb=total / GIB,
        host_available_memory_gb=available / GIB,
        cgroup_memory_limit_gb=(
            cgroup_limit / GIB if cgroup_limit is not None else None
        ),
        cgroup_memory_current_gb=(
            cgroup_current / GIB if cgroup_current is not None else None
        ),
        effective_available_memory_gb=effective_available / GIB,
    )


@dataclass(frozen=True)
class ResourceLimits:
    max_run_workers: int = 10
    max_heavy_workers: int = 10
    max_io_workers: int = 6
    memory_budget_gb: float = 600.0
    memory_reserve_gb: float = 300.0
    applywarp_memory_gb: float = 48.0
    mri_convert_memory_gb: float = 24.0
    effective_memory_budget_gb: float = 600.0


DEFAULT_BATCH_EXECUTION = {
    "max_session_prepare_workers": 2,
    "max_run_workers": 10,
    "max_heavy_workers": 10,
    "max_io_workers": 6,
    "applywarp_memory_gb": 48.0,
    "mri_convert_memory_gb": 24.0,
    "memory_budget_gb": 600.0,
    "memory_reserve_gb": 300.0,
    "glm_session_workers": 2,
    "resource_sample_interval_seconds": 5.0,
    "max_attempts": 1,
}


def resolve_resource_limits(
    values: Optional[Mapping[str, object]] = None,
    *,
    system: Optional[SystemResources] = None,
) -> Tuple[ResourceLimits, SystemResources]:
    resolved = dict(DEFAULT_BATCH_EXECUTION)
    if values:
        resolved.update(values)
    resources = system or discover_system_resources()
    configured_budget = float(resolved["memory_budget_gb"])
    reserve = float(resolved["memory_reserve_gb"])
    available_after_reserve = max(
        0.0, resources.effective_available_memory_gb - reserve
    )
    effective_budget = min(configured_budget, available_after_reserve)
    configured_run_workers = int(resolved["max_run_workers"])
    limits = ResourceLimits(
        max_run_workers=min(
            configured_run_workers,
            resources.affinity_cpus,
        ),
        max_heavy_workers=int(resolved["max_heavy_workers"]),
        max_io_workers=int(resolved["max_io_workers"]),
        memory_budget_gb=configured_budget,
        memory_reserve_gb=reserve,
        applywarp_memory_gb=float(resolved["applywarp_memory_gb"]),
        mri_convert_memory_gb=float(resolved["mri_convert_memory_gb"]),
        effective_memory_budget_gb=effective_budget,
    )
    numeric = {
        "max_run_workers": limits.max_run_workers,
        "max_heavy_workers": limits.max_heavy_workers,
        "max_io_workers": limits.max_io_workers,
        "memory_budget_gb": limits.memory_budget_gb,
        "applywarp_memory_gb": limits.applywarp_memory_gb,
        "mri_convert_memory_gb": limits.mri_convert_memory_gb,
    }
    invalid = [name for name, value in numeric.items() if value <= 0]
    if invalid:
        raise ValueError(
            "resource limits must be positive: " + ", ".join(sorted(invalid))
        )
    if limits.memory_reserve_gb < 0:
        raise ValueError("memory_reserve_gb must be non-negative")
    largest = max(limits.applywarp_memory_gb, limits.mri_convert_memory_gb)
    if effective_budget < largest:
        raise ValueError(
            f"effective memory budget {effective_budget:.2f} GiB cannot fit "
            f"one task reservation of {largest:.2f} GiB"
        )
    return limits, resources


def resource_memory_contract(
    limits: ResourceLimits, telemetry: Mapping[str, object]
) -> Dict[str, object]:
    """Compare observed command RSS peaks with scheduler reservations."""
    raw_peaks = telemetry.get("peak_rss_by_command_bytes", {})
    peaks = raw_peaks if isinstance(raw_peaks, Mapping) else {}
    reservations = {
        "applywarp": float(limits.applywarp_memory_gb),
        "mri_convert": float(limits.mri_convert_memory_gb),
    }
    commands: Dict[str, object] = {}
    for command, reserved_gb in reservations.items():
        observed_bytes = int(peaks.get(command, 0))
        within_reservation = observed_bytes <= reserved_gb * GIB
        commands[command] = {
            "reserved_memory_gb": reserved_gb,
            "observed_peak_rss_bytes": observed_bytes,
            "observed_peak_rss_gb": observed_bytes / GIB,
            "within_reservation": within_reservation,
        }
    return {
        "valid": all(
            bool(item["within_reservation"])
            for item in commands.values()
        ),
        "commands": commands,
    }


@dataclass(frozen=True)
class ResourceRequest:
    run: int = 0
    heavy: int = 0
    io: int = 0
    memory_gb: float = 0.0
    resource_class: str = "light"

    def as_dict(self) -> Dict[str, object]:
        return asdict(self)


class ResourceLease(AbstractContextManager):
    def __init__(
        self,
        manager: "ResourceManager",
        request: ResourceRequest,
        owner: str,
    ) -> None:
        self.manager = manager
        self.request = request
        self.owner = owner
        self.released = False

    def __enter__(self) -> "ResourceLease":
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        self.release()

    def release(self) -> None:
        if not self.released:
            self.manager.release(self.request, self.owner)
            self.released = True


class ResourceManager:
    """Make run/heavy/IO/memory admission decisions under one lock."""

    def __init__(self, limits: ResourceLimits):
        self.limits = limits
        self._condition = threading.Condition()
        self._used_run = 0
        self._used_heavy = 0
        self._used_io = 0
        self._used_memory_gb = 0.0
        self._shutdown = False
        self._waiting: Dict[str, str] = {}
        self._peak = {
            "run": 0,
            "heavy": 0,
            "io": 0,
            "memory_gb": 0.0,
        }

    def command_request(self, command: Sequence[str]) -> ResourceRequest:
        name = Path(str(command[0])).name if command else ""
        if name == "applywarp":
            return ResourceRequest(
                heavy=1,
                io=1,
                memory_gb=self.limits.applywarp_memory_gb,
                resource_class="heavy",
            )
        if name == "mri_convert":
            return ResourceRequest(
                heavy=1,
                io=1,
                memory_gb=self.limits.mri_convert_memory_gb,
                resource_class="io-heavy",
            )
        if name in {"slicetimer", "mcflirt", "epi_reg", "bbregister"}:
            return ResourceRequest(resource_class="cpu")
        return ResourceRequest(resource_class="light")

    def validate_request(self, request: ResourceRequest) -> None:
        limits = self.limits
        impossible = []
        if request.run > limits.max_run_workers:
            impossible.append("run")
        if request.heavy > limits.max_heavy_workers:
            impossible.append("heavy")
        if request.io > limits.max_io_workers:
            impossible.append("io")
        if request.memory_gb > limits.effective_memory_budget_gb:
            impossible.append("memory")
        if impossible:
            raise ValueError(
                f"resource request {request.resource_class!r} can never fit: "
                + ", ".join(impossible)
            )

    def _wait_reason(self, request: ResourceRequest) -> Optional[str]:
        limits = self.limits
        if self._used_run + request.run > limits.max_run_workers:
            return "run_tokens"
        if self._used_heavy + request.heavy > limits.max_heavy_workers:
            return "heavy_tokens"
        if self._used_io + request.io > limits.max_io_workers:
            return "io_tokens"
        if (
            self._used_memory_gb + request.memory_gb
            > limits.effective_memory_budget_gb + 1e-9
        ):
            return "reserved_memory"
        return None

    def _allocate(
        self, request: ResourceRequest, owner: str
    ) -> ResourceLease:
        self._waiting.pop(owner, None)
        self._used_run += request.run
        self._used_heavy += request.heavy
        self._used_io += request.io
        self._used_memory_gb += request.memory_gb
        self._peak["run"] = max(self._peak["run"], self._used_run)
        self._peak["heavy"] = max(self._peak["heavy"], self._used_heavy)
        self._peak["io"] = max(self._peak["io"], self._used_io)
        self._peak["memory_gb"] = max(
            self._peak["memory_gb"], self._used_memory_gb
        )
        return ResourceLease(self, request, owner)

    def try_acquire(
        self, request: ResourceRequest, *, owner: str
    ) -> Optional[ResourceLease]:
        """Acquire immediately or return None without occupying a worker."""
        self.validate_request(request)
        with self._condition:
            if self._shutdown:
                raise CancellationError("resource manager is shutting down")
            reason = self._wait_reason(request)
            if reason is not None:
                self._waiting[owner] = reason
                return None
            return self._allocate(request, owner)

    def acquire(
        self,
        request: ResourceRequest,
        *,
        owner: str,
        cancellation: Optional[CancellationToken] = None,
    ) -> ResourceLease:
        self.validate_request(request)
        with self._condition:
            while True:
                if self._shutdown:
                    raise CancellationError("resource manager is shutting down")
                if cancellation is not None:
                    cancellation.check()
                reason = self._wait_reason(request)
                if reason is None:
                    return self._allocate(request, owner)
                self._waiting[owner] = reason
                self._condition.wait(timeout=0.2)

    def release(self, request: ResourceRequest, owner: str) -> None:
        with self._condition:
            self._used_run -= request.run
            self._used_heavy -= request.heavy
            self._used_io -= request.io
            self._used_memory_gb -= request.memory_gb
            if min(self._used_run, self._used_heavy, self._used_io) < 0:
                raise RuntimeError("resource accounting underflow")
            if self._used_memory_gb < -1e-9:
                raise RuntimeError("reserved-memory accounting underflow")
            self._used_memory_gb = max(0.0, self._used_memory_gb)
            self._waiting.pop(owner, None)
            self._condition.notify_all()

    def shutdown(self) -> None:
        with self._condition:
            self._shutdown = True
            self._condition.notify_all()

    def snapshot(self) -> Dict[str, object]:
        with self._condition:
            return {
                "limits": asdict(self.limits),
                "used": {
                    "run": self._used_run,
                    "heavy": self._used_heavy,
                    "io": self._used_io,
                    "memory_gb": self._used_memory_gb,
                },
                "peak": dict(self._peak),
                "waiting": dict(self._waiting),
                "shutdown": self._shutdown,
            }


def _process_stat(pid: int) -> Optional[Dict[str, Union[int, float, str]]]:
    root = Path("/proc") / str(pid)
    try:
        stat_text = (root / "stat").read_text(encoding="utf-8")
        closing = stat_text.rfind(")")
        fields = stat_text[closing + 2 :].split()
        status_lines = (root / "status").read_text(encoding="utf-8").splitlines()
    except (OSError, ValueError):
        return None
    status: Dict[str, int] = {}
    for line in status_lines:
        name, separator, remainder = line.partition(":")
        if separator and name in {"VmRSS", "VmHWM"}:
            tokens = remainder.strip().split()
            if tokens and tokens[0].isdigit():
                status[name] = int(tokens[0]) * 1024
    io_values = {"read_bytes": 0, "write_bytes": 0}
    try:
        for line in (root / "io").read_text(encoding="utf-8").splitlines():
            name, separator, value = line.partition(":")
            if separator and name in io_values:
                io_values[name] = int(value.strip())
    except (OSError, ValueError):
        pass
    ticks = float(os.sysconf("SC_CLK_TCK"))
    return {
        "pid": pid,
        "state": fields[0],
        "ppid": int(fields[1]),
        "process_group": int(fields[2]),
        "cpu_seconds": (int(fields[11]) + int(fields[12])) / ticks,
        "start_ticks": int(fields[19]),
        "rss_bytes": status.get("VmRSS", 0),
        "peak_rss_bytes": status.get("VmHWM", 0),
        **io_values,
    }


def process_start_ticks(pid: int) -> Optional[int]:
    """Read the kernel start-time token used to distinguish PID reuse."""
    item = _process_stat(int(pid))
    return int(item["start_ticks"]) if item is not None else None


def process_matches(
    pid: int,
    start_ticks: int,
    argv: Optional[Sequence[str]] = None,
) -> bool:
    """Return whether a live process still matches a durable command record."""
    item = _process_stat(int(pid))
    if (
        item is None
        or item.get("state") == "Z"
        or int(item["start_ticks"]) != int(start_ticks)
    ):
        return False
    if argv is None:
        return True
    try:
        command_line = (
            Path("/proc")
            .joinpath(str(pid), "cmdline")
            .read_bytes()
            .split(b"\0")
        )
        observed = [
            value.decode("utf-8", errors="surrogateescape")
            for value in command_line
            if value
        ]
    except OSError:
        # PID plus kernel start ticks uniquely identify the process even when
        # procfs command-line access is restricted.
        return True
    return observed == [str(value) for value in argv]


def sample_process_tree(root_pid: int) -> Dict[str, object]:
    stats: Dict[int, Dict[str, Union[int, float, str]]] = {}
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit():
            continue
        item = _process_stat(int(entry.name))
        if item is not None:
            stats[int(entry.name)] = item
    descendants = {root_pid}
    changed = True
    while changed:
        changed = False
        for pid, item in stats.items():
            if pid not in descendants and int(item["ppid"]) in descendants:
                descendants.add(pid)
                changed = True
    selected = [stats[pid] for pid in sorted(descendants) if pid in stats]
    return {
        "root_pid": root_pid,
        "pids": [int(item["pid"]) for item in selected],
        "processes": len(selected),
        "cpu_seconds": sum(float(item["cpu_seconds"]) for item in selected),
        "rss_bytes": sum(int(item["rss_bytes"]) for item in selected),
        "peak_rss_bytes": sum(int(item["peak_rss_bytes"]) for item in selected),
        "read_bytes": sum(int(item["read_bytes"]) for item in selected),
        "write_bytes": sum(int(item["write_bytes"]) for item in selected),
        "root_start_ticks": (
            int(stats[root_pid]["start_ticks"]) if root_pid in stats else None
        ),
    }


class TelemetryWriter:
    """Serialize process samples through one dedicated JSONL writer."""

    _STOP = object()

    def __init__(self, path: Union[Path, str]):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._queue: "queue.Queue[object]" = queue.Queue()
        self._summary_lock = threading.Lock()
        self._samples = 0
        self._peak_rss_bytes = 0
        self._peak_by_command: Dict[str, int] = {}
        self._thread = threading.Thread(
            target=self._write_loop,
            name="fmri-telemetry-writer",
            daemon=True,
        )
        self._thread.start()

    def emit(self, payload: Mapping[str, object]) -> None:
        record = {"timestamp": utc_now(), **dict(payload)}
        self._queue.put(record)

    def _write_loop(self) -> None:
        with self.path.open("a", encoding="utf-8") as handle:
            while True:
                item = self._queue.get()
                if item is self._STOP:
                    self._queue.task_done()
                    break
                record = dict(item)
                handle.write(json.dumps(record, ensure_ascii=False) + "\n")
                handle.flush()
                rss = int(record.get("rss_bytes", 0))
                command = str(record.get("command", "unknown"))
                with self._summary_lock:
                    self._samples += 1
                    self._peak_rss_bytes = max(self._peak_rss_bytes, rss)
                    self._peak_by_command[command] = max(
                        self._peak_by_command.get(command, 0), rss
                    )
                self._queue.task_done()

    def close(self) -> None:
        if self._thread.is_alive():
            self._queue.put(self._STOP)
            self._thread.join(timeout=30)
        if self._thread.is_alive():
            raise RuntimeError("telemetry writer did not stop")

    def summary(self) -> Dict[str, object]:
        with self._summary_lock:
            return {
                "samples": self._samples,
                "peak_rss_bytes": self._peak_rss_bytes,
                "peak_rss_gb": self._peak_rss_bytes / GIB,
                "peak_rss_by_command_bytes": dict(self._peak_by_command),
            }


class SubjectWorkdirLock(AbstractContextManager):
    """Reject concurrent coordinators targeting one subject output tree."""

    def __init__(
        self,
        path: Union[Path, str],
        *,
        plan_id: str,
        subject: str,
    ):
        self.path = Path(path)
        self.plan_id = plan_id
        self.subject = subject
        self._handle = None
        self._depth = 0

    @property
    def held(self) -> bool:
        return self._handle is not None

    def _write_owner(self) -> None:
        if self._handle is None:
            raise RuntimeError("subject workdir lock is not held")
        payload = {
            "host": socket.gethostname(),
            "pid": os.getpid(),
            "plan_id": self.plan_id,
            "subject": self.subject,
            "started_at": self._started_at,
        }
        self._handle.seek(0)
        self._handle.truncate()
        json.dump(payload, self._handle, ensure_ascii=False, sort_keys=True)
        self._handle.write("\n")
        self._handle.flush()
        os.fsync(self._handle.fileno())

    def acquire(self) -> "SubjectWorkdirLock":
        if self.held:
            self._depth += 1
            return self
        self.path.parent.mkdir(parents=True, exist_ok=True)
        handle = self.path.open("a+", encoding="utf-8")
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            handle.seek(0)
            owner = handle.read().strip() or "unknown owner"
            handle.close()
            raise RuntimeError(
                f"subject workdir is locked by another coordinator: {owner}"
            ) from error
        self._handle = handle
        self._depth = 1
        self._started_at = utc_now()
        self._write_owner()
        return self

    def update_plan_id(self, plan_id: str) -> None:
        if not plan_id:
            raise ValueError("plan_id must be non-empty")
        self.plan_id = str(plan_id)
        self._write_owner()

    def release(self) -> None:
        if self._handle is None:
            return
        if self._depth > 1:
            self._depth -= 1
            return
        fcntl.flock(self._handle.fileno(), fcntl.LOCK_UN)
        self._handle.close()
        self._handle = None
        self._depth = 0

    def __enter__(self) -> "SubjectWorkdirLock":
        return self.acquire()

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        self.release()
