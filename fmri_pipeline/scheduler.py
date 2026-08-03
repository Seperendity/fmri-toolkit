"""Deterministic dependency tracking and fair cross-session run selection."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from typing import Deque, Dict, Iterable, List, Mapping, Optional, Sequence, Set


TERMINAL_TASK_STATES = {
    "completed",
    "failed",
    "blocked_dependency",
    "interrupted",
}


@dataclass(frozen=True)
class QueueTask:
    task_id: str
    session: str
    run: str
    dependencies: Sequence[str] = ()
    critical: bool = False


class DependencyTracker:
    def __init__(
        self,
        dependencies: Mapping[str, Sequence[str]],
        *,
        completed: Iterable[str] = (),
    ):
        self.dependencies = {
            task_id: tuple(task_dependencies)
            for task_id, task_dependencies in dependencies.items()
        }
        self.statuses = {
            task_id: ("completed" if task_id in set(completed) else "pending")
            for task_id in self.dependencies
        }
        missing = sorted(
            {
                dependency
                for values in self.dependencies.values()
                for dependency in values
                if dependency not in self.dependencies
            }
        )
        if missing:
            raise ValueError(
                "task graph references unknown dependencies: "
                + ", ".join(missing)
            )
        self.refresh()

    def refresh(self) -> None:
        changed = True
        while changed:
            changed = False
            for task_id, dependencies in self.dependencies.items():
                if self.statuses[task_id] in TERMINAL_TASK_STATES | {"running"}:
                    continue
                dependency_states = [
                    self.statuses[dependency] for dependency in dependencies
                ]
                if any(
                    state in {"failed", "blocked_dependency", "interrupted"}
                    for state in dependency_states
                ):
                    if self.statuses[task_id] != "blocked_dependency":
                        self.statuses[task_id] = "blocked_dependency"
                        changed = True
                elif all(state == "completed" for state in dependency_states):
                    if self.statuses[task_id] != "ready":
                        self.statuses[task_id] = "ready"
                        changed = True
                elif self.statuses[task_id] == "ready":
                    self.statuses[task_id] = "pending"
                    changed = True

    def set_status(self, task_id: str, status: str) -> None:
        if task_id not in self.statuses:
            raise KeyError(task_id)
        self.statuses[task_id] = status
        self.refresh()

    def status(self, task_id: str) -> str:
        return self.statuses[task_id]

    def wait_reason(self, task_id: str) -> Optional[str]:
        if self.statuses[task_id] != "pending":
            return None
        incomplete = [
            dependency
            for dependency in self.dependencies[task_id]
            if self.statuses[dependency] != "completed"
        ]
        return (
            "dependencies:" + ",".join(incomplete)
            if incomplete
            else None
        )


class RoundRobinRunQueue:
    """Select ascending runs with stable chronological session fairness."""

    def __init__(self, session_order: Sequence[str]):
        if len(set(session_order)) != len(session_order):
            raise ValueError("session order contains duplicates")
        self.session_order = list(session_order)
        self._queues: Dict[str, Deque[QueueTask]] = {
            session: deque() for session in self.session_order
        }
        self._queued: Set[str] = set()
        self._cursor = 0

    def add(self, tasks: Iterable[QueueTask]) -> None:
        grouped: Dict[str, List[QueueTask]] = {}
        for task in tasks:
            if task.session not in self._queues:
                raise ValueError(f"unknown session: {task.session}")
            if task.task_id in self._queued:
                continue
            grouped.setdefault(task.session, []).append(task)
            self._queued.add(task.task_id)
        for session, values in grouped.items():
            ordered = sorted(values, key=lambda item: int(item.run))
            self._queues[session].extend(ordered)

    def pop(self) -> Optional[QueueTask]:
        for session in self.session_order:
            queue = self._queues[session]
            for index, task in enumerate(queue):
                if task.critical:
                    del queue[index]
                    self._queued.remove(task.task_id)
                    return task

        count = len(self.session_order)
        for offset in range(count):
            index = (self._cursor + offset) % count
            session = self.session_order[index]
            queue = self._queues[session]
            if not queue:
                continue
            task = queue.popleft()
            self._queued.remove(task.task_id)
            self._cursor = (index + 1) % count
            return task
        return None

    def __len__(self) -> int:
        return sum(len(values) for values in self._queues.values())

    def snapshot(self) -> Dict[str, List[str]]:
        return {
            session: [task.task_id for task in self._queues[session]]
            for session in self.session_order
        }
