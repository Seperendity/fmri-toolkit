"""Prompt construction for the visual QC judge.

The visual model is a *judge only*: it inspects rendered QC reportlets and
returns a structured verdict. It never decides preprocessing strategy.
Every prompt fixes the output contract (strict JSON) and the evaluation
rubric so that verdicts stay comparable across runs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional


CHECKPOINTS = ("t1_extraction", "bold_to_t1")

VERDICT_VALUES = ("PASS", "REVIEW", "FAIL")

SYSTEM_PROMPT = """You are a quality-control judge for fMRI preprocessing.

You inspect rendered QC images and decide whether the preprocessing step
is acceptable. You are NOT allowed to suggest or choose preprocessing
methods; your only job is to judge what you see.

For every request you must reply with EXACTLY one JSON object and nothing
else - no markdown fences, no commentary:

{
  "verdict": "PASS" | "REVIEW" | "FAIL",
  "confidence": <float between 0 and 1>,
  "reason": "<one or two short sentences citing what you see>"
}

Verdict semantics:
- PASS   : no visible problem; the step can proceed without human review.
- REVIEW : suspicious but not conclusive; a human should look at this run.
- FAIL   : obvious failure that a human must fix or exclude.

Confidence expresses how sure you are about the verdict itself
(0.0 = guessing, 1.0 = certain). Use the full scale; do not cluster at 0.9.

Judge conservatively: when you genuinely cannot tell, return REVIEW with a
low confidence instead of guessing PASS or FAIL."""

_RUBRICS = {
    "t1_extraction": {
        "title": "T1 brain extraction",
        "images": ["anat-brain-extraction.png"],
        "rubric": """The image shows the original T1w volume next to the
extracted brain mask result. Judge the brain extraction:

FAIL when you see any of:
- large chunks of brain tissue removed (cut cortex, missing cerebellar or
  temporal lobes, sliced-off top of the head);
- the extraction kept almost nothing or an obviously wrong structure.

REVIEW when you see any of:
- small pieces of non-brain tissue remaining (skull rim, dura, eyes,
  neck fat) that survive in the "brain" panel;
- slightly ragged boundaries nibbling into cortex;
- isolated voxels/floating fragments away from the main brain mass.

PASS when the extracted brain keeps all visible brain tissue with clean
boundaries and essentially no non-brain residue."""
    },
    "bold_to_t1": {
        "title": "BOLD-to-T1 registration",
        "images": [
            "run-{run}-bold-to-t1-fixed.png",
            "run-{run}-bold-to-t1-moving.png",
        ],
        "rubric": """The first image shows the T1 brain with structural
white-matter boundary contours. The second shows the registered BOLD
reference in the same space as a mosaic of slices. Judge whether the BOLD
aligns with the anatomy:

FAIL when you see any of:
- a gross global offset or rotation (BOLD clearly shifted by many voxels
  relative to the anatomy across all slices);
- the BOLD reference showing a different orientation than the anatomy.

REVIEW when you see any of:
- local misalignment concentrated in inferior temporal or orbitofrontal
  regions (common susceptibility area);
- boundary contours systematically falling outside the BOLD brain edge,
  or BOLD signal spilling past the anatomical boundary in several slices;
- ventricles or midline structures visibly offset between modalities.

PASS when contours follow the BOLD brain edge consistently across slices
with no regional offset."""
    },
}



# Opt-in focused evidence: frozen just like the original full mosaics.
_PAIRED_REGISTRATION = {
    "title": "BOLD-to-T1 registration",
    "images": ["run-{run}-bold-to-t1-paired.png"],
    "rubric": 'You are evaluating BOLD-to-T1 registration from a single comparison image. Both are slice mosaics on the SAME anatomical grid, with identical slice locations and scale. The TOP row is the fixed T1 reference. The BOTTOM row is the registered BOLD reference. Each column is a matched slice pair. In BOTH rows the blue lines are the SAME fixed T1 WHITE-MATTER boundary, not a BOLD-derived outline and not the outer brain/skull boundary. White matter normally lies INSIDE the brain; blue lines need not follow the outer edge. BOLD/T1 contrast differs, and small signal dropouts alone do not establish global misregistration.\n\nExamine the actual pixels before judging. Compare corresponding axial and coronal panels for systematic left/right displacement, the midline and overall location of gray brain tissue relative to the fixed blue contours. Compare sagittal panels for other offsets. Look for asymmetric displacement repeated in multiple central slices: contours extending into background on one side while the BOLD tissue is displaced to the opposite side. Distinguish a consistent global shift from an isolated local dropout. Cite the specific view(s) and spatial mismatch or agreement observed, rather than repeating an acceptance criterion.\n\nFAIL: clear global translation/rotation or orientation error supported by multiple slices. REVIEW: uncertain or localized discrepancy, insufficient visible detail, or missing/unreadable evidence. PASS: the cross-image comparison supports acceptable alignment with no clear global or substantial regional mismatch. Do not infer correctness from the task description or non-registration metrics. Return exactly one JSON object with verdict (PASS/REVIEW/FAIL), confidence (0 to 1, your subjective confidence only), and reason (up to 3 sentences of actual observations).',
}
_PAIRED_REGISTRATION["system"] = _PAIRED_REGISTRATION["rubric"]


def _definition(checkpoint: str, registration_view: str = "mosaic") -> Dict[str, Any]:
    if registration_view not in ("mosaic", "paired"):
        raise ValueError("registration_view must be mosaic or paired")
    if checkpoint == "bold_to_t1" and registration_view == "paired":
        return _PAIRED_REGISTRATION
    return _RUBRICS[checkpoint]


def _format_images(patterns: List[str], run: str) -> List[str]:
    return [pattern.format(run=run) for pattern in patterns]


def checkpoint_rubric(checkpoint: str, registration_view: str = "mosaic") -> str:
    return _definition(checkpoint, registration_view)["rubric"]


def required_checkpoint_images(checkpoint: str, reportlet_dir: Path, run: str,
                               registration_view: str = "mosaic") -> List[Path]:
    return [reportlet_dir / name for name in
            _format_images(_definition(checkpoint, registration_view)["images"], run)]


def resolve_checkpoint_images(
    checkpoint: str, reportlet_dir: Path, run: str,
    registration_view: str = "mosaic",
) -> List[Path]:
    """Return existing PNG paths for a checkpoint's required images."""

    definition = _definition(checkpoint, registration_view)
    paths: List[Path] = []
    for name in _format_images(definition["images"], run):
        candidate = reportlet_dir / name
        if candidate.exists():
            paths.append(candidate)
    return paths


def _format_metrics_block(metrics: Optional[Dict[str, Any]]) -> str:
    metric_lines = []
    for name, value in sorted((metrics or {}).items()):
        if isinstance(value, (int, float)) and value is not None:
            metric_lines.append(f"- {name}: {value:.4g}")
        elif isinstance(value, str):
            metric_lines.append(f"- {name}: {value}")
    return (
        "\n\nQuantitative metrics for this run:\n" + "\n".join(metric_lines)
        if metric_lines
        else ""
    )


def _format_user_text(
    definition: Dict[str, Any],
    *,
    subject: str,
    session: str,
    run: str,
    metrics: Optional[Dict[str, Any]],
) -> str:
    if definition is _PAIRED_REGISTRATION:
        return "Evaluate the attached registration evidence."
    # Shared anatomy has no run-specific motion context. The exact prompt is
    # therefore reusable when the anatomical images are identical across runs.
    if definition is _RUBRICS["t1_extraction"]:
        return f"""Checkpoint: {definition['title']}

{definition['rubric']}

Inspect the attached image(s) and reply with exactly one JSON object:
{{"verdict": "...", "confidence": ..., "reason": "..."}}"""
    return f"""Checkpoint: {definition['title']}
Subject {subject}, session {session}, run {run}.{_format_metrics_block(metrics)}

{definition['rubric']}

Inspect the attached image(s) and reply with exactly one JSON object:
{{"verdict": "...", "confidence": ..., "reason": "..."}}"""


def build_messages(
    checkpoint: str,
    *,
    subject: str,
    session: str,
    run: str,
    metrics: Optional[Dict[str, Any]] = None,
    image_paths: List[Path] = (),
    registration_view: str = "mosaic",
) -> List[Dict[str, Any]]:
    """Build an OpenAI-compatible multimodal chat payload."""

    definition = _definition(checkpoint, registration_view)
    user_text = _format_user_text(
        definition, subject=subject, session=session, run=run, metrics=metrics
    )
    content: List[Dict[str, Any]] = [{"type": "text", "text": user_text}]
    for path in image_paths:
        content.append(
            {
                "type": "image_url",
                "image_url": {"url": _image_data_url(path)},
            }
        )
    return [
        {"role": "system", "content": definition.get("system", SYSTEM_PROMPT)},
        {"role": "user", "content": content},
    ]


def build_flat_prompt(
    checkpoint: str,
    *,
    subject: str,
    session: str,
    run: str,
    metrics: Optional[Dict[str, Any]] = None,
    registration_view: str = "mosaic",
) -> str:
    """Build the same judge contract as one flat text prompt.

    Used by transports without structured chat messages (the ``codex``
    CLI): system prompt and rubric travel as plain text, images are
    attached out-of-band by the caller.
    """

    definition = _definition(checkpoint, registration_view)
    user_text = _format_user_text(
        definition, subject=subject, session=session, run=run, metrics=metrics
    )
    system = definition.get("system", SYSTEM_PROMPT)
    return f"{system}\n\n---\n\n{user_text}"


def _image_data_url(path: Path) -> str:
    import base64

    encoded = base64.b64encode(Path(path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{encoded}"


def _extract_json_object(text: str) -> Optional[str]:
    """Return the first top-level ``{...}`` span, or ``None``.

    Best-effort recovery for judge answers that wrap the verdict JSON in
    conversational prose. Depth counting treats braces inside strings
    naively, so this is only a fallback after strict parsing fails.
    """

    start = text.find("{")
    if start == -1:
        return None
    depth = 0
    for index in range(start, len(text)):
        character = text[index]
        if character == "{":
            depth += 1
        elif character == "}":
            depth -= 1
            if depth == 0:
                return text[start : index + 1]
    return None


def parse_judge_response(text: str, checkpoint: str) -> Dict[str, Any]:
    """Parse and validate the model's JSON answer.

    Raises ``ValueError`` when the answer is not a valid, complete verdict
    object; callers treat that as a judge error.
    """

    cleaned = text.strip()
    if cleaned.startswith("```"):
        cleaned = cleaned.strip("`")
        if cleaned.lower().startswith("json"):
            cleaned = cleaned[4:]
        cleaned = cleaned.strip()
    try:
        payload = json.loads(cleaned)
    except json.JSONDecodeError:
        # Hosted chat models often prepend/append prose around the JSON
        # object; recover the embedded object before giving up.
        candidate = _extract_json_object(cleaned)
        if candidate is None:
            raise ValueError(
                f"judge response is not valid JSON: {cleaned[:80]!r}"
            )
        try:
            payload = json.loads(candidate)
        except json.JSONDecodeError as error:
            raise ValueError(
                f"judge response is not valid JSON: {error}"
            ) from error
    if not isinstance(payload, dict):
        raise ValueError("judge response is not a JSON object")
    verdict = str(payload.get("verdict", "")).upper()
    if verdict not in VERDICT_VALUES:
        raise ValueError(f"invalid verdict value: {payload.get('verdict')!r}")
    confidence = payload.get("confidence")
    if isinstance(confidence, bool) or not isinstance(confidence, (int, float)):
        raise ValueError(f"invalid confidence value: {confidence!r}")
    confidence = float(confidence)
    if not math.isfinite(confidence) or confidence < 0.0 or confidence > 1.0:
        raise ValueError(f"confidence out of range: {confidence}")
    reason = payload.get("reason")
    if reason is not None:
        reason = str(reason).strip() or None
    return {
        "verdict": verdict,
        "confidence": confidence,
        "checkpoint": checkpoint,
        "reason": reason,
    }
