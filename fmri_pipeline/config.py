"""Strict pipeline configuration and layered override handling."""

from __future__ import annotations

import copy
import hashlib
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import (
    Any,
    Dict,
    Iterable,
    List,
    Mapping,
    MutableMapping,
    Optional,
    Tuple,
    Union,
)

import yaml


class ConfigError(ValueError):
    """Raised when a pipeline configuration is invalid or ambiguous."""


DEFAULT_FSL_DIR = "/usr/local/fsl"
DEFAULT_FREESURFER_HOME = "/usr/local/freesurfer"
DEFAULT_SUBJECTS_DIR = "/usr/local/freesurfer/subjects"


REQUIRED_SECTIONS = {
    "dataset",
    "outputs",
    "selection",
    "conversion",
    "anatomical",
    "preprocessing",
    "glm",
    "freesurfer",
    "surface",
    "beta_extraction",
    "execution",
    "review",
}

REQUIRED_SECTION_FIELDS = {
    "dataset": {"id", "input_type", "root", "additional_sources"},
    "outputs": {
        "workdir",
        "bids_dir",
        "preproc_dir",
        "glm_dir",
        "surface_dir",
        "masked_beta_dir",
        "qc_dir",
        "logs_dir",
        "state_db",
    },
    "selection": {"subjects", "sessions", "tasks", "runs", "exclude"},
    "conversion": {
        "enabled",
        "overwrite",
        "command",
        "dcm2bids_config",
        "series_rules",
    },
    "anatomical": {"t1_selector", "bet_fraction", "wm_threshold", "gm_threshold"},
    "preprocessing": {
        "slice_timing",
        "dummy_scans",
        "distortion_correction",
        "fieldmap_delta_te_ms",
        "output_voxel_size",
        "max_parallel_runs",
    },
    "glm": {
        "mode",
        "hemispheres",
        "fallback_model",
        "design",
        "stimdur",
        "drop_last_trs",
        "options",
    },
    "freesurfer": {"mode", "subjects_dir", "subject_mapping"},
    "surface": {
        "space",
        "smoothing_fwhm",
        "mask",
        "functional_projection",
        "filename_style",
    },
    "beta_extraction": {"stimuli_per_run", "remove_every_n"},
    "execution": {
        "runner",
        "max_cpus",
        "max_memory_gb",
        "overwrite",
        "fsl_dir",
        "freesurfer_home",
    },
    "review": {"parameters", "notes", "candidates"},
}

OPTIONAL_SECTIONS = {
    "qc_judge": {
        "thresholds",
        "min_anomaly_group_size",
        "anomaly_z_threshold",
        "visual",
    },
}

SECTION_FIELDS = {
    "dataset": {"id", "input_type", "root", "additional_sources", "authors"},
    "outputs": {
        "workdir",
        "bids_dir",
        "preproc_dir",
        "glm_dir",
        "surface_dir",
        "masked_beta_dir",
        "qc_dir",
        "logs_dir",
        "state_db",
    },
    "selection": {"subjects", "sessions", "tasks", "runs", "exclude"},
    "conversion": {
        "enabled",
        "overwrite",
        "command",
        "dcm2bids_config",
        "series_rules",
    },
    "anatomical": {"t1_selector", "bet_fraction", "wm_threshold", "gm_threshold"},
    "preprocessing": {
        "slice_timing",
        "dummy_scans",
        "distortion_correction",
        "fieldmap_delta_te_ms",
        "output_voxel_size",
        "max_parallel_runs",
    },
    "glm": {
        "mode",
        "hemispheres",
        "fallback_model",
        "design",
        "stimdur",
        "drop_last_trs",
        "options",
    },
    "freesurfer": {"mode", "subjects_dir", "subject_mapping"},
    "surface": {
        "space",
        "smoothing_fwhm",
        "mask",
        "functional_projection",
        "filename_style",
    },
    "beta_extraction": {"stimuli_per_run", "remove_every_n", "start_stim_idx"},
    "execution": {
        "runner",
        "max_cpus",
        "max_memory_gb",
        "overwrite",
        "fsl_dir",
        "freesurfer_home",
    },
    "review": {"parameters", "notes", "candidates"},
    **OPTIONAL_SECTIONS,
}

ALLOWED_PARAMETER_STATES = {
    "auto_verified",
    "confirmed",
    "needs_confirmation",
    "missing",
    "conflict",
}
BLOCKING_PARAMETER_STATES = {"needs_confirmation", "missing", "conflict"}
DESIGN_REQUIRED_STAGES = {
    "validate_design",
    "glmsingle",
    "project_func_surface",
    "volume_to_surface",
    "mask_betas",
    "qc_report",
    "all",
}
DEFERRED_DESIGN_POINTERS = (
    "/glm/design",
    "/glm/drop_last_trs",
    "/glm/stimdur",
)


def _with_processing_defaults(data: Mapping[str, Any]) -> Dict[str, Any]:
    """Normalize legacy configs to the current, history-compatible behavior."""
    normalized = copy.deepcopy(dict(data))
    preprocessing = normalized.get("preprocessing")
    if isinstance(preprocessing, dict):
        preprocessing.setdefault("max_parallel_runs", 1)
    execution = normalized.get("execution")
    if isinstance(execution, dict):
        execution.setdefault("fsl_dir", DEFAULT_FSL_DIR)
        execution.setdefault("freesurfer_home", DEFAULT_FREESURFER_HOME)
    glm = normalized.get("glm")
    if isinstance(glm, dict):
        glm.setdefault("mode", "surface_first")
        glm.setdefault("hemispheres", ["lh", "rh"])
        glm.setdefault("fallback_model", "typeb_if_typed_missing")
    surface = normalized.get("surface")
    if isinstance(surface, dict):
        surface.setdefault(
            "functional_projection",
            {
                "interpolation": "trilin",
                "projection_fraction": 0.5,
                "cortex_only": True,
                "smooth_before_glm": False,
            },
        )
        surface.setdefault("filename_style", "legacy_underscore")
    return normalized


def _is_within(path: Path, parent: Path) -> bool:
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def _deep_merge(target: MutableMapping[str, Any], values: Mapping[str, Any]) -> None:
    for key, value in values.items():
        if isinstance(value, Mapping) and isinstance(target.get(key), MutableMapping):
            _deep_merge(target[key], value)
        else:
            target[key] = copy.deepcopy(value)


def _flatten(mapping: Mapping[str, Any], prefix: str = "") -> Iterable[Tuple[str, Any]]:
    for key, value in mapping.items():
        path = f"{prefix}/{key}"
        if isinstance(value, Mapping):
            yield from _flatten(value, path)
        else:
            yield path, value


@dataclass(frozen=True)
class PipelineConfig:
    """Validated configuration wrapper.

    The underlying mapping stays serializable so it can remain the single source
    of truth written to ``pipeline.yaml``.
    """

    data: Dict[str, Any]
    source: Optional[Path] = None

    @classmethod
    def from_file(cls, path: Union[Path, str]) -> "PipelineConfig":
        source = Path(path).expanduser().resolve()
        with source.open("r", encoding="utf-8") as handle:
            loaded = yaml.safe_load(handle)
        if not isinstance(loaded, dict):
            raise ConfigError("pipeline config must be a YAML mapping")
        config = cls(_with_processing_defaults(loaded), source)
        config.validate_schema()
        return config

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "PipelineConfig":
        config = cls(_with_processing_defaults(data))
        config.validate_schema()
        return config

    def save(self, path: Union[Path, str]) -> Path:
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("w", encoding="utf-8") as handle:
            yaml.safe_dump(self.data, handle, sort_keys=False, allow_unicode=True)
        return destination

    @property
    def workdir(self) -> Path:
        return Path(self.data["outputs"]["workdir"]).expanduser().resolve()

    @property
    def session_workdir(self) -> Path:
        return self.source.parent if self.source is not None else self.workdir

    @property
    def state_db(self) -> Path:
        return Path(self.data["outputs"]["state_db"]).expanduser().resolve()

    @property
    def design_pending(self) -> bool:
        return self.data["glm"]["design"].get("provider") == "pending"

    def validate_schema(self) -> None:
        allowed_top = (
            REQUIRED_SECTIONS
            | set(OPTIONAL_SECTIONS)
            | {"schema_version", "overrides"}
        )
        unknown_top = sorted(set(self.data) - allowed_top)
        if unknown_top:
            raise ConfigError(f"unknown top-level fields: {', '.join(unknown_top)}")
        missing = sorted(REQUIRED_SECTIONS - set(self.data))
        if missing:
            raise ConfigError(f"missing required sections: {', '.join(missing)}")
        if self.data.get("schema_version") != 1:
            raise ConfigError("schema_version must be 1")

        for section, allowed in SECTION_FIELDS.items():
            value = self.data.get(section)
            if value is None and section not in REQUIRED_SECTIONS:
                continue
            if not isinstance(value, dict):
                raise ConfigError(f"{section} must be a mapping")
            unknown = sorted(set(value) - allowed)
            if unknown:
                raise ConfigError(f"unknown fields in {section}: {', '.join(unknown)}")
            if section not in REQUIRED_SECTION_FIELDS:
                # Optional section (e.g. qc_judge): field names were checked
                # against `allowed` above; it has no mandatory fields.
                continue
            missing_fields = sorted(REQUIRED_SECTION_FIELDS[section] - set(value))
            if missing_fields:
                raise ConfigError(
                    f"missing fields in {section}: {', '.join(missing_fields)}"
                )

        outputs = self.data["outputs"]
        workdir = Path(outputs["workdir"]).expanduser().resolve()
        for name, value in outputs.items():
            path = Path(value).expanduser().resolve()
            if name != "workdir" and not _is_within(path, workdir):
                raise ConfigError(f"outputs.{name} must be inside outputs.workdir")

        dataset = self.data["dataset"]
        authors = dataset.get("authors", [])
        if not isinstance(authors, list) or any(
            not isinstance(author, str) or not author.strip() for author in authors
        ):
            raise ConfigError("dataset.authors must be a list of non-empty strings")
        if dataset["input_type"] != "dicom":
            raise ConfigError("dataset.input_type currently supports only dicom")

        selection = self.data["selection"]
        label_patterns = {
            "subjects": r"sub-[A-Za-z0-9]+",
            "sessions": r"ses-[A-Za-z0-9]+",
            "tasks": r"[A-Za-z0-9]+",
        }
        for key in ("subjects", "sessions", "tasks"):
            if not isinstance(selection.get(key), list) or not selection[key]:
                raise ConfigError(f"selection.{key} must be a non-empty list")
            if any(
                not isinstance(item, str) or not re.fullmatch(label_patterns[key], item)
                for item in selection[key]
            ):
                raise ConfigError(f"selection.{key} contains an invalid BIDS label")
            if len(selection[key]) != 1:
                raise ConfigError(
                    f"selection.{key} must contain exactly one value; "
                    "use one config/workdir per subject and session"
                )
        runs = selection.get("runs")
        if not isinstance(runs, list) or not runs:
            raise ConfigError("selection.runs must be a non-empty list")
        if any(
            not isinstance(run, str) or not re.fullmatch(r"\d{2}", run) for run in runs
        ):
            raise ConfigError(
                "selection.runs values must use two-digit labels such as '01'"
            )
        if len(set(runs)) != len(runs):
            raise ConfigError("selection.runs must not contain duplicates")
        if runs != sorted(runs, key=int):
            raise ConfigError(
                "selection.runs must be in ascending order; the first run drives "
                "shared bbregister outputs"
            )

        design = self.data["glm"]["design"]
        if not isinstance(design, dict):
            raise ConfigError("glm.design must be a mapping")
        allowed_design_fields = {
            "provider",
            "path",
            "run_axis",
            "selected_run_indices",
            "drop_inactive_conditions",
        }
        unknown_design_fields = sorted(set(design) - allowed_design_fields)
        if unknown_design_fields:
            raise ConfigError(
                "unknown fields in glm.design: " + ", ".join(unknown_design_fields)
            )
        provider = design.get("provider", "external_npy")
        if provider not in {"external_npy", "pending"}:
            raise ConfigError(f"unsupported glm.design.provider: {provider!r}")
        if provider == "external_npy" and not design.get("path"):
            raise ConfigError("external_npy glm.design requires a path")
        if provider == "pending" and design.get("path") not in {None, ""}:
            raise ConfigError("pending glm.design must not contain a path")
        indices = design.get("selected_run_indices")
        if not isinstance(indices, list) or len(indices) != len(runs):
            raise ConfigError(
                "glm.design.selected_run_indices must contain one index per selection.runs entry"
            )
        if any(
            not isinstance(index, int) or isinstance(index, bool) or index < 0
            for index in indices
        ):
            raise ConfigError(
                "glm.design.selected_run_indices must be non-negative integers"
            )
        if len(set(indices)) != len(indices):
            raise ConfigError(
                "glm.design.selected_run_indices must not contain duplicates"
            )
        expected_indices = [int(run) - 1 for run in runs]
        if indices != expected_indices:
            raise ConfigError(
                "glm.design.selected_run_indices must map each run label to run - 1; "
                f"expected {expected_indices}"
            )
        if design.get("run_axis", 1) != 1:
            raise ConfigError("glm.design.run_axis must be 1 for repository designs")
        drop_inactive = design.get("drop_inactive_conditions", False)
        if not isinstance(drop_inactive, bool):
            raise ConfigError("glm.design.drop_inactive_conditions must be boolean")
        if drop_inactive:
            raise ConfigError(
                "glm.design.drop_inactive_conditions must be false to match "
                "the validated single-session GLMsingle workflow"
            )

        options = self.data["glm"]["options"]
        required_options = {"wantlibrary", "wantglmdenoise", "wantfracridge"}
        if not isinstance(options, dict) or set(options) != required_options:
            raise ConfigError(
                "glm.options must contain exactly wantlibrary, wantglmdenoise, "
                "and wantfracridge"
            )
        if any(not isinstance(options[name], bool) for name in required_options):
            raise ConfigError("glm.options values must be boolean")

        glm = self.data["glm"]
        if glm["mode"] not in {"surface_first", "volume_first"}:
            raise ConfigError("glm.mode must be surface_first or volume_first")
        if glm["hemispheres"] != ["lh", "rh"]:
            raise ConfigError(
                "glm.hemispheres must be ['lh', 'rh'] to preserve legacy "
                "hemisphere ordering"
            )
        if glm["fallback_model"] != "typeb_if_typed_missing":
            raise ConfigError("glm.fallback_model must be typeb_if_typed_missing")

        surface = self.data["surface"]
        if surface["space"] not in {"fsaverage", "fsaverage5"}:
            raise ConfigError("surface.space must be fsaverage or fsaverage5")
        fwhm = surface["smoothing_fwhm"]
        if (
            not isinstance(fwhm, (int, float))
            or isinstance(fwhm, bool)
            or not math.isfinite(float(fwhm))
            or fwhm < 0
        ):
            raise ConfigError("surface.smoothing_fwhm must be finite and non-negative")
        mask_template = surface["mask"]
        if not isinstance(mask_template, str) or mask_template.count("{hemi}") != 1:
            raise ConfigError(
                "surface.mask must contain exactly one {hemi} placeholder"
            )
        try:
            mask_template.format(hemi="lh")
        except (IndexError, KeyError, ValueError) as error:
            raise ConfigError(
                "surface.mask contains an unsupported placeholder"
            ) from error

        projection = surface["functional_projection"]
        expected_projection = {
            "interpolation": "trilin",
            "projection_fraction": 0.5,
            "cortex_only": True,
            "smooth_before_glm": False,
        }
        if projection != expected_projection:
            raise ConfigError(
                "surface.functional_projection must exactly match the historical "
                f"surface-first settings: {expected_projection}"
            )
        if surface["filename_style"] != "legacy_underscore":
            raise ConfigError("surface.filename_style must be legacy_underscore")

        extraction = self.data["beta_extraction"]
        stimuli_per_run = extraction["stimuli_per_run"]
        if stimuli_per_run == "from_design":
            pass
        elif isinstance(stimuli_per_run, int) and not isinstance(
            stimuli_per_run, bool
        ):
            if stimuli_per_run <= 0:
                raise ConfigError(
                    "beta_extraction.stimuli_per_run must be positive"
                )
        elif isinstance(stimuli_per_run, list):
            if len(stimuli_per_run) != len(runs):
                raise ConfigError(
                    "beta_extraction.stimuli_per_run must contain one count per run"
                )
            if any(
                not isinstance(count, int)
                or isinstance(count, bool)
                or count <= 0
                for count in stimuli_per_run
            ):
                raise ConfigError(
                    "beta_extraction.stimuli_per_run values must be positive integers"
                )
        else:
            raise ConfigError(
                "beta_extraction.stimuli_per_run must be a positive integer, "
                "a per-run integer list, or 'from_design'"
            )
        remove_every_n = extraction["remove_every_n"]
        if remove_every_n is not None and (
            not isinstance(remove_every_n, int)
            or isinstance(remove_every_n, bool)
            or remove_every_n <= 0
        ):
            raise ConfigError(
                "beta_extraction.remove_every_n must be a positive integer or null"
            )
        start_stim_idx = extraction.get("start_stim_idx", 0)
        if (
            not isinstance(start_stim_idx, int)
            or isinstance(start_stim_idx, bool)
            or start_stim_idx < 0
        ):
            raise ConfigError(
                "beta_extraction.start_stim_idx must be a non-negative integer"
            )

        if glm["mode"] == "surface_first":
            historical_checks = {
                "glm.stimdur": glm["stimdur"] == 3.0,
                "glm.options": all(options.values()),
                "surface.space": surface["space"] == "fsaverage5",
                "surface.smoothing_fwhm": float(surface["smoothing_fwhm"]) == 4.0,
            }
            mismatches = [
                name for name, matches_history in historical_checks.items()
                if not matches_history
            ]
            if mismatches:
                raise ConfigError(
                    "surface_first must match the historical processing parameters; "
                    "mismatched fields: " + ", ".join(mismatches)
                )

        conversion = self.data["conversion"]
        if conversion["enabled"] is not True:
            raise ConfigError("conversion.enabled must be true for DICOM input")
        if not isinstance(conversion["overwrite"], bool):
            raise ConfigError("conversion.overwrite must be boolean")
        if conversion["series_rules"] != []:
            raise ConfigError(
                "conversion.series_rules is not an execution input; keep it empty "
                "and edit conversion.dcm2bids_config instead"
            )

        anatomical = self.data["anatomical"]
        selector = anatomical["t1_selector"]
        if not isinstance(selector, dict):
            raise ConfigError("anatomical.t1_selector must be a mapping")
        strategy = selector.get("strategy")
        if strategy == "same_session_first_valid":
            if selector != {"strategy": "same_session_first_valid"}:
                raise ConfigError(
                    "same_session_first_valid t1_selector accepts no extra fields"
                )
        elif strategy == "shared_session_preprocessed":
            required = {"strategy", "source_session", "t1_path", "preproc_dir"}
            if set(selector) != required:
                raise ConfigError(
                    "shared_session_preprocessed t1_selector requires exactly "
                    "source_session, t1_path, and preproc_dir"
                )
            if not isinstance(selector["source_session"], str) or not re.fullmatch(
                r"ses-[A-Za-z0-9]+", selector["source_session"]
            ):
                raise ConfigError("shared anatomy source_session is not a BIDS label")
            for field in ("t1_path", "preproc_dir"):
                if not isinstance(selector[field], str) or not selector[field]:
                    raise ConfigError(f"shared anatomy {field} must be a path string")
        else:
            raise ConfigError(
                "anatomical.t1_selector strategy must be same_session_first_valid "
                "or shared_session_preprocessed"
            )

        mapping = self.data["freesurfer"]["subject_mapping"]
        if not isinstance(mapping, dict):
            raise ConfigError("freesurfer.subject_mapping must be a mapping")
        subjects_dir = self.data["freesurfer"]["subjects_dir"]
        if not isinstance(subjects_dir, str) or not subjects_dir.strip():
            raise ConfigError(
                "freesurfer.subjects_dir must be a non-empty path string"
            )
        freesurfer_mode = self.data["freesurfer"]["mode"]
        if freesurfer_mode not in {"existing", "recon_all", "disabled"}:
            raise ConfigError(f"unsupported freesurfer.mode: {freesurfer_mode!r}")

        preprocessing = self.data["preprocessing"]
        slice_timing = preprocessing["slice_timing"]
        if not isinstance(slice_timing, dict):
            raise ConfigError("preprocessing.slice_timing must be a mapping")
        slice_timing_mode = slice_timing.get("mode")
        if slice_timing_mode == "from_bids":
            if slice_timing != {"mode": "from_bids"}:
                raise ConfigError("from_bids slice_timing accepts no extra fields")
        elif slice_timing_mode == "fixed_file":
            if set(slice_timing) != {"mode", "path"}:
                raise ConfigError(
                    "fixed_file slice_timing requires exactly mode and path"
                )
            if not isinstance(slice_timing["path"], str) or not slice_timing["path"]:
                raise ConfigError("fixed_file slice_timing path must be non-empty")
        else:
            raise ConfigError(
                "preprocessing.slice_timing mode must be from_bids or fixed_file"
            )
        if preprocessing["dummy_scans"] != 0:
            raise ConfigError("preprocessing.dummy_scans currently supports only 0")
        if preprocessing["distortion_correction"] != "siemens_phasediff":
            raise ConfigError(
                "preprocessing.distortion_correction currently supports only siemens_phasediff"
            )
        max_parallel_runs = preprocessing["max_parallel_runs"]
        if (
            not isinstance(max_parallel_runs, int)
            or isinstance(max_parallel_runs, bool)
            or max_parallel_runs < 1
        ):
            raise ConfigError(
                "preprocessing.max_parallel_runs must be a positive integer"
            )
        execution = self.data["execution"]
        for name in ("fsl_dir", "freesurfer_home"):
            value = execution[name]
            if not isinstance(value, str) or not value.strip():
                raise ConfigError(
                    f"execution.{name} must be a non-empty path string"
                )
        if (
            not isinstance(execution["max_cpus"], int)
            or isinstance(execution["max_cpus"], bool)
            or execution["max_cpus"] < 1
        ):
            raise ConfigError("execution.max_cpus must be a positive integer")
        if max_parallel_runs > execution["max_cpus"]:
            raise ConfigError(
                "preprocessing.max_parallel_runs cannot exceed execution.max_cpus"
            )
        if (
            not isinstance(execution["max_memory_gb"], (int, float))
            or isinstance(execution["max_memory_gb"], bool)
            or execution["max_memory_gb"] <= 0
        ):
            raise ConfigError("execution.max_memory_gb must be positive")
        if execution["runner"] != "local":
            raise ConfigError("execution.runner currently supports only local")
        if not isinstance(execution["overwrite"], bool):
            raise ConfigError("execution.overwrite must be boolean")

        reviews = self.data["review"].get("parameters", {})
        if not isinstance(reviews, dict):
            raise ConfigError("review.parameters must be a mapping")
        for pointer, item in reviews.items():
            if not isinstance(item, dict):
                raise ConfigError(f"review parameter {pointer} must be a mapping")
            state = item.get("status")
            if state not in ALLOWED_PARAMETER_STATES:
                raise ConfigError(f"invalid status for {pointer}: {state!r}")
            if not item.get("source"):
                raise ConfigError(f"review parameter {pointer} is missing source")

        qc_judge = self.data.get("qc_judge")
        if qc_judge is not None:
            judge_thresholds = qc_judge.get("thresholds", {})
            if not isinstance(judge_thresholds, dict) or any(
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or not math.isfinite(float(value))
                for value in judge_thresholds.values()
            ):
                raise ConfigError(
                    "qc_judge.thresholds must map threshold names to finite numbers"
                )
            group_size = qc_judge.get("min_anomaly_group_size", 5)
            if (
                not isinstance(group_size, int)
                or isinstance(group_size, bool)
                or group_size < 2
            ):
                raise ConfigError(
                    "qc_judge.min_anomaly_group_size must be an integer >= 2"
                )
            z_threshold = qc_judge.get("anomaly_z_threshold", 3.0)
            if (
                not isinstance(z_threshold, (int, float))
                or isinstance(z_threshold, bool)
                or not math.isfinite(float(z_threshold))
                or z_threshold <= 0
            ):
                raise ConfigError(
                    "qc_judge.anomaly_z_threshold must be a positive finite number"
                )
            visual = qc_judge.get("visual", {})
            if not isinstance(visual, dict):
                raise ConfigError("qc_judge.visual must be a mapping")
            unknown_visual = sorted(
                set(visual)
                - {
                    "enabled",
                    "provider",
                    "base_url",
                    "model",
                    "api_key_file",
                    "api_key_env",
                    "timeout_seconds",
                    "max_retries",
                    "concurrency",
                    "registration_view",
                    "enable_thinking",
                    "max_tokens",
                    "checkpoints",
                    "seed",
                }
            )
            if unknown_visual:
                raise ConfigError(
                    "unknown fields in qc_judge.visual: "
                    + ", ".join(unknown_visual)
                )
            if visual.get("registration_view", "mosaic") not in ("mosaic", "paired"):
                raise ConfigError("qc_judge.visual.registration_view must be mosaic or paired")
            if not isinstance(visual.get("enable_thinking", False), bool):
                raise ConfigError("qc_judge.visual.enable_thinking must be a boolean")
            max_tokens = visual.get("max_tokens", 512)
            if not isinstance(max_tokens, int) or isinstance(max_tokens, bool) or max_tokens < 1:
                raise ConfigError("qc_judge.visual.max_tokens must be a positive integer")
            if (visual.get("enable_thinking", False) and
                    str(visual.get("provider", "vllm")).strip().lower() != "vllm"):
                raise ConfigError("qc_judge.visual.enable_thinking requires provider vllm")
            provider = visual.get("provider")
            if provider is not None and str(provider).strip().lower() not in (
                "vllm",
                "deepseek",
                "codex",
            ):
                raise ConfigError(
                    "qc_judge.visual.provider must be one of: "
                    "vllm, deepseek, codex"
                )

        overrides = self.data.get("overrides", [])
        if not isinstance(overrides, list):
            raise ConfigError("overrides must be a list")
        for index, override in enumerate(overrides):
            if not isinstance(override, dict) or set(override) != {"match", "set"}:
                raise ConfigError(f"override {index} must contain only match and set")
            if not isinstance(override["match"], dict) or not isinstance(
                override["set"], dict
            ):
                raise ConfigError(f"override {index} match/set must be mappings")

    def unresolved_parameters(
        self, target_stage: Optional[str] = None
    ) -> List[Tuple[str, str]]:
        result = []
        for pointer, item in self.data["review"].get("parameters", {}).items():
            if item["status"] in BLOCKING_PARAMETER_STATES:
                if (
                    target_stage is not None
                    and self.design_pending
                    and target_stage not in DESIGN_REQUIRED_STAGES
                    and pointer.startswith(DEFERRED_DESIGN_POINTERS)
                ):
                    continue
                result.append((pointer, item["status"]))
        return sorted(result)

    def assert_runnable(
        self,
        target_stage: str = "validate_design",
        *,
        require_native_surface_geometry: bool = True,
    ) -> None:
        if self.design_pending and target_stage in DESIGN_REQUIRED_STAGES:
            raise ConfigError(
                f"target stage {target_stage!r} requires a design matrix; "
                "attach the session design first"
            )
        unresolved = self.unresolved_parameters(target_stage)
        if unresolved:
            detail = ", ".join(f"{pointer}={state}" for pointer, state in unresolved)
            raise ConfigError(
                f"configuration has unresolved scientific parameters: {detail}"
            )
        subject = self.data["selection"]["subjects"][0]
        if self.data["freesurfer"]["mode"] != "disabled" and not self.data[
            "freesurfer"
        ]["subject_mapping"].get(subject):
            raise ConfigError(f"no FreeSurfer mapping for {subject}")
        if self.data["selection"]["exclude"]:
            raise ConfigError(
                "selection.exclude is not applied by the single-session executor; "
                "remove excluded runs from selection.runs instead"
            )
        if self.data.get("overrides"):
            raise ConfigError(
                "overrides are not yet applied by the single-session executor; "
                "edit the per-session config values directly"
            )

        required_inputs = {}
        if (
            not self.design_pending
            and target_stage in DESIGN_REQUIRED_STAGES
        ):
            required_inputs["glm.design.path"] = Path(
                self.data["glm"]["design"]["path"]
            )
        slice_timing = self.data["preprocessing"]["slice_timing"]
        if slice_timing["mode"] == "fixed_file":
            required_inputs["preprocessing.slice_timing.path"] = Path(
                slice_timing["path"]
            )
        required_inputs.update(
            {
                "conversion.dcm2bids_config": Path(
                    self.data["conversion"]["dcm2bids_config"]
                ),
                "dataset.root": Path(self.data["dataset"]["root"]),
            }
        )
        for label, path in required_inputs.items():
            expanded = path.expanduser()
            expected = (
                expanded.is_dir() if label == "dataset.root" else expanded.is_file()
            )
            if not expected:
                raise ConfigError(
                    f"{label} does not exist or has the wrong type: {expanded}"
                )

        surface_stages = {
            "project_func_surface",
            "volume_to_surface",
            "mask_betas",
            "qc_report",
            "all",
        }
        if target_stage in surface_stages:
            subject = self.data["selection"]["subjects"][0]
            freesurfer = self.data["freesurfer"]
            if freesurfer["mode"] == "disabled":
                raise ConfigError(
                    "FreeSurfer cannot be disabled for volume_to_surface"
                )
            recon_name = freesurfer["subject_mapping"].get(subject)
            subjects_dir = Path(freesurfer["subjects_dir"])
            surface_subjects = [self.data["surface"]["space"]]
            if (
                freesurfer["mode"] == "existing"
                and require_native_surface_geometry
            ):
                surface_subjects.insert(0, recon_name)
            required_surfaces = []
            for name in surface_subjects:
                if not name:
                    continue
                for hemi in ("lh", "rh"):
                    for surface_name in ("white", "pial", "sphere.reg"):
                        required_surfaces.append(
                            subjects_dir / name / "surf" / f"{hemi}.{surface_name}"
                        )
            missing_surfaces = [
                str(path) for path in required_surfaces if not path.is_file()
            ]
            if missing_surfaces:
                raise ConfigError(
                    "required FreeSurfer geometry is missing: "
                    + ", ".join(missing_surfaces)
                )
        if target_stage in {"mask_betas", "qc_report", "all"}:
            mask_template = self.data["surface"]["mask"]
            missing_masks = [
                mask_template.format(hemi=hemi)
                for hemi in ("lh", "rh")
                if not Path(mask_template.format(hemi=hemi)).is_file()
            ]
            if missing_masks:
                raise ConfigError(
                    "required surface masks are missing: " + ", ".join(missing_masks)
                )

        anatomical = self.data["anatomical"]
        for name in ("bet_fraction", "wm_threshold", "gm_threshold"):
            value = anatomical[name]
            if (
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or not 0 < value <= 1
            ):
                raise ConfigError(f"anatomical.{name} must be in (0, 1]")
        preprocessing = self.data["preprocessing"]
        delta_te = preprocessing["fieldmap_delta_te_ms"]
        if (
            not isinstance(delta_te, (int, float))
            or isinstance(delta_te, bool)
            or delta_te <= 0
        ):
            raise ConfigError("preprocessing.fieldmap_delta_te_ms must be positive")
        voxel_size = preprocessing["output_voxel_size"]
        if (
            not isinstance(voxel_size, list)
            or len(voxel_size) != 3
            or any(
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or value <= 0
                for value in voxel_size
            )
        ):
            raise ConfigError(
                "preprocessing.output_voxel_size must have three positive values"
            )
        glm = self.data["glm"]
        if (
            not isinstance(glm["stimdur"], (int, float))
            or isinstance(glm["stimdur"], bool)
            or glm["stimdur"] <= 0
        ):
            raise ConfigError("glm.stimdur must be positive")
        if not self.design_pending or target_stage in DESIGN_REQUIRED_STAGES:
            if (
                not isinstance(glm["drop_last_trs"], int)
                or isinstance(glm["drop_last_trs"], bool)
                or glm["drop_last_trs"] < 0
            ):
                raise ConfigError("glm.drop_last_trs must be a non-negative integer")

    def resolved_for(self, subject: str, session: str, run: str) -> Dict[str, Any]:
        """Apply global < subject < session < run overrides with conflict checks."""
        result = copy.deepcopy(self.data)
        applicable: List[Tuple[int, int, Dict[str, Any]]] = []
        expected = {"subject": subject, "session": session, "run": run}
        for index, override in enumerate(self.data.get("overrides", [])):
            match = override["match"]
            if any(expected.get(key) != value for key, value in match.items()):
                continue
            specificity = len(match)
            applicable.append((specificity, index, override["set"]))

        seen: Dict[Tuple[int, str], Any] = {}
        for specificity, index, values in sorted(applicable):
            for pointer, value in _flatten(values):
                key = (specificity, pointer)
                if key in seen and seen[key] != value:
                    raise ConfigError(
                        f"conflicting overrides at specificity {specificity} for {pointer}"
                    )
                seen[key] = value
            _deep_merge(result, values)
        return result

    def signature(self, sections: Iterable[str]) -> str:
        payload = {name: self.data[name] for name in sections}
        if self.data.get("overrides"):
            payload["overrides"] = self.data["overrides"]
        encoded = json.dumps(
            payload, sort_keys=True, separators=(",", ":"), default=str
        )
        return hashlib.sha256(encoded.encode("utf-8")).hexdigest()
