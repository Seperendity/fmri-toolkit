# fMRI Toolkit

<p align="right">
  <strong>English</strong> | <a href="README.zh-CN.md">简体中文</a>
</p>

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)
[![FreeSurfer](https://img.shields.io/badge/FreeSurfer-6.0.0-green.svg)](https://surfer.nmr.mgh.harvard.edu/)
[![FSL](https://img.shields.io/badge/FSL-6.0.5-orange.svg)](https://fsl.fmrib.ox.ac.uk/fsl/)

This toolkit provides a highly configurable fMRI data processing framework
designed specifically for multi-session visual tasks. It delivers an end-to-end
automated workflow that takes raw DICOM data and validated design matrices as
inputs, seamlessly integrating BIDS conversion, anatomical preprocessing,
cross-session scheduling, surface GLMs, single-trial activation estimation, and
pipeline-wide quality control. To meet the challenges of large-scale
neuroimaging computation, the framework incorporates frozen plans, state
management, I/O records, and structured logging. These capabilities make the
system highly robust and enable reliable resumability and end-to-end data
provenance.

> This is research software. A successful command or automated check does not
> constitute scientific quality approval. Registration, motion, design matrices,
> surfaces, and betas still require manual review.

The current package metadata is **0.1.0 Alpha**, and no formal release tag has
been created. See the [release checklist](RELEASE_CHECKLIST.md) for the boundaries
between CI, real-data acceptance, and publishing, together with the required
evidence.

## Core Capabilities

- **Configuration driven:** Keep data selection, scientific parameters, resources,
  and output paths in reviewable configuration files.
- **Multi-session orchestration:** Order sessions by acquisition time and share T1,
  FreeSurfer, and registration work.
- **Dynamic run queue:** Refill work across a subject while independently limiting
  heavy computation, I/O, and memory.
- **Two GLM scopes:** Fit independent session models or one unified cross-session
  Type-D model.
- **Resumable execution:** Control reuse through state, frozen or versioned plans,
  task receipts, and output validation.
- **Stage-specific QC:** Cover BIDS, preprocessing, design, surfaces, GLMs, and
  betas while keeping manual review boundaries explicit.
- **Traceable outputs:** Retain resolved configurations, commands, version
  fingerprints, reports, and trial/condition metadata.

## Processing Flow

```text
DICOM sessions
  -> discovery, configuration, and manual confirmation
  -> BIDS conversion, formal validation, and DICOM/BIDS audit
  -> ses-01 T1 + per-session field maps + FreeSurfer
  -> subject-level rolling queue: epi_ready -> applywarp -> downsample
  -> visual preprocessing QC
  -> design, run, and TR validation
  -> unsmoothed BOLD projection to LH/RH fsaverage5
       |-> independent session GLM -> separate LH/RH fits with joint model-type selection -> 4 mm beta smoothing -> masked beta + QC
       `-> unified cross-session Type-D GLM -> 4 mm beta smoothing -> global/session beta
```

See the [standard processing protocol](STANDARD_PROCESSING_PROTOCOL.md) for the
public stage DAG, internal queue phases, dependencies, and differences between
the two GLM scopes.

## Installation

Use an isolated Python environment:

```bash
python -m pip install -e '.[glm]'
fmri-agent --help
```

The complete workflow also requires dcm2niix, dcm2bids, BIDS Validator, FSL, and
FreeSurfer. The currently validated imaging environment uses **FSL 6.0.5** and
**FreeSurfer 6.0.0**. See
[Runtime Environment, Configuration, and Resource Management](STANDARD_PROCESSING_PROTOCOL.md#4-运行环境配置与资源管理)
for exact runtime constraints, environment variables, version-recording
requirements, and executable path rules.

## Quick Start

The following is the recommended multi-session path when design matrices are
already available. Replace angle-bracketed placeholders with real values. See
the protocol for input layouts, design naming, and deferred design attachment.

### 1. Plan a Batch

```bash
fmri-agent plan-batch \
  --data-root <SUBJECT_SOURCE_DIR> \
  --design-root <SUBJECT_SOURCE_DIR>/Session_design \
  --workdir <SUBJECT_WORKDIR> \
  --subject sub-XX \
  --dataset-id <DATASET_ID> \
  --author "<AUTHOR>" \
  --freesurfer-subject <FREESURFER_SUBJECT> \
  --anatomy-session ses-01
```

`plan-batch` requires `--data-root`, `--workdir`, `--subject`, and
`--freesurfer-subject`. These identify the common parent directory for all
acquisition sessions from one participant, that participant's processing output
directory, the BIDS subject label, and the FreeSurfer reconstruction directory
under `SUBJECTS_DIR` (for example, `sub04_recon`). The default configuration
uses an existing FreeSurfer reconstruction. The executor validates this mapping
before starting tasks and uses it for later registration and surface projection,
so it cannot be omitted. `--dataset-id` and a reusable `--author` populate BIDS
dataset metadata. Supply other parameters as required by the data and experiment;
see the protocol for details.

When `ses-01` contains no T1w DICOM series, reuse a previously verified T1w
image by adding:

```bash
  --external-t1 /path/to/sub-XX_ses-01_T1w.nii.gz
```

The matching JSON sidecar is required. Planning fully reads the NIfTI voxel
data, copies the image and a privacy-sanitized sidecar into the isolated
`ses-01` BIDS tree, and records separate source and staged hashes before
requiring participant identity confirmation. Omit this option when `ses-01`
already contains a T1w series. Providing both a DICOM T1w series and
`--external-t1` is an error.

This command discovers data, derives parameters, and creates plans. It does not
run image processing:

- `batch.yaml`: The subject-level entry point and scheduling source for all later
  batch commands. `confirm-batch`, `run-preprocess-sessions`, and the batch GLM
  commands read it through `--batch` to determine chronological sessions, shared
  anatomy dependencies, each session's `pipeline.yaml`, batch resource settings,
  and review status.
- `batch_manifest.tsv`: A tabular view of the session mapping for manually
  reviewing acquisition times, runs, T1 data, designs, and configuration paths.
- `ses-XX/pipeline.yaml`: The complete executable configuration for one session.
  It freezes inputs, outputs, DICOM mappings, preprocessing, FreeSurfer, GLM,
  resources, and parameter review state. Later commands execute against these
  configurations.
- `ses-XX/run_manifest.json`: The required frozen mapping from discovered DICOM
  series to BIDS run labels. Later commands validate this file; they do not
  recreate it.

Preflight checks bind every config and companion manifest to the batch subject,
session, run selection, source directory, and work directory.

Treat the complete `plan-batch` work directory as one indivisible execution
plan. Do not copy or hand-create only `batch.yaml` or individual
`pipeline.yaml` files.

### 2. Review and Confirm

Review session order, subject identity, T1 data, field maps, run mappings,
designs, FreeSurfer mappings, and resource settings, then record the reviewer:

```bash
fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>
```

### 3. Run the Cross-Session Preprocessing Queue

```bash
fmri-agent run-preprocess-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions 01,02,03
```

`--sessions` accepts comma-separated session numbers such as `01,03,05`. Use
`all`, or omit the option, to process every session in the batch. When only
later sessions are selected, the queue automatically adds `ses-01` as a
dependency but runs only its `run-01` to prepare shared anatomy and registration;
other `ses-01` runs are not treated as requested work. The first execution
writes the selected sessions to a frozen `batch_preprocess_plan.json`. Resume an
interrupted run with the same selection and resource settings.

This command is the complete multi-session image preprocessing entry point. It
runs or resumes BIDS conversion and validation, shared anatomy, FreeSurfer
checks, per-session field-map processing, and functional preprocessing for the
selected BOLD runs, ending at `preprocess_func`. When the command succeeds, fMRI
image preprocessing is complete for the selected sessions.

After an interruption, rerun the same `run-preprocess-sessions` command to reuse
completed tasks. See the protocol for resource defaults, overrides, and detailed
recovery rules.

### 4. Review Preprocessing QC

Generate a self-contained HTML report from existing outputs for each session
under review:

```bash
fmri-agent build-qc-report \
  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
```

Open `<SUBJECT_WORKDIR>/ses-01/qc/qc_report.html` and manually review motion,
distortion, registration, temporal behavior, and coverage. Repeat with the
corresponding configuration for each remaining session.

### 5. Automated QC Judging (optional)

Once the visual report exists, `qc-judge` screens every run quantitatively
(FD, standardized DVARS, within-session robust-z anomalies) and optionally
asks a vision model to judge the rendered reportlets. Single-session mode:

```bash
fmri-agent qc-judge  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
fmri-agent qc-review --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
fmri-agent qc-label  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml \
  --run 09 --label pass --reviewer YOUR_NAME
```

Batch mode judges a whole subject in one call: every session is judged with
its own pipeline configuration (including its own `qc_judge` thresholds and
visual settings), sessions without a visual payload are reported as
`skipped` instead of failing, and an aggregate `batch_qc_judge.json` report
plus a cross-session triage page `batch_qc_dashboard.html` are written next
to `batch.yaml`. The dashboard links each session name to its human-review
page:

```bash
fmri-agent qc-judge --batch <SUBJECT_WORKDIR>/batch.yaml \
  [--sessions 01,02] [--skip-visual] [--force]
```

Human labeling accepts comma-separated bulk form; one verdict is written to
several run records at once (nothing is written when any record is missing):

```bash
fmri-agent qc-label --config ... --runs 02,04,05 --label pass \
  --reviewer YOUR_NAME
```

The visual judge is configured under `qc_judge.visual` in the session YAML:

```yaml
qc_judge:
  thresholds:
    mean_fd_mm: 0.3
  min_anomaly_group_size: 5
  visual:
    enabled: true
    provider: vllm   # vllm | deepseek | codex
    concurrency: 2
```

- `vllm` (default): any OpenAI-compatible endpoint (`base_url`, `model`,
  optional `api_key_file`). Intended for self-hosted VLMs such as Qwen.
- `deepseek`: hosted DeepSeek API; export `DEEPSEEK_API_KEY` and use
  `model: deepseek-v4-flash-vision-exp` — the only DeepSeek model that
  accepts image input, experimental upstream.
- `codex`: drives a locally installed, logged-in Codex CLI (`codex login`),
  so ChatGPT/Codex subscription access works without an API key; set
  `model:` only to pin a specific Codex model.

For an exploratory BOLD-to-T1 check with matched, enlarged slices, add
`registration_view: paired`, `enable_thinking: true`, and `max_tokens: 8192`
under `qc_judge.visual` (the thinking switch requires `provider: vllm`).
Regenerate QC reports first to create `run-XX-bold-to-t1-paired.png`;
missing paired evidence is not replaced by the old mosaics. The default remains
`mosaic`, thinking off, and 512 output tokens. All three settings participate
in cache identity; paired images and their rubric are frozen for review.
Output truncation becomes ERROR rather than an accepted verdict. This optional
view checks three matched slices and is not a validated screen for every local
registration defect; see the pilot plan for measured results and limitations.

QC reports also include independent registration signal-support metrics and a
bounded ROI view with full-slice context. The check validates physical grids and
millimetre units, then measures fixed white matter without nearby BOLD signal.
Dropout and limited coverage can also cause discrepancies, so these are descriptive
evidence. Development-fitted review thresholds and VLM combination rules are
currently evaluated only in isolated experiments, not used for automatic release.
See the [QC pilot plan](docs/development/qc-uncertainty-v1-plan.md).

The agent only screens runs. FAIL/REVIEW verdicts require human confirmation
through `qc-label`, and every record keeps reviewer provenance for later
agreement analysis (`fmri-agent qc-export`).

For independent registration annotations, use `qc-review --config ... --blind --checkpoint bold_to_t1`.
The page includes every case using frozen evidence and omits model judgments. Label with the
page's evidence ID; `qc-export --config ... --format annotations` exports all expert events
without overwriting previous opinions. See the [QC pilot plan](docs/development/qc-uncertainty-v1-plan.md)
for commands and current implementation boundaries.

### 6. Choose the GLM Scope

Independent session models fit each session separately. The batch prefix is used
only to keep stimulus offsets stable.

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-XX \
  --sessions 01,02,03
```

A unified cross-session model first prepares surface BOLD for every target
session, then fits one strict Type-D model using a reviewed global design.

```bash
fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions 01,02,03 \
  --from-stage validate_design \
  --stage project_func_surface

fmri-agent run-glm-cross-session \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-XX \
  --sessions 01,02,03 \
  --global-design <GLOBAL_DESIGN.npy>
```

See the protocol for the global design payload, profile, Type-D restrictions,
and cross-session output contract.

## Output Overview

| Category | Primary contents |
|---|---|
| Planning and audit | Batch/session configurations, manifest, frozen or versioned plans, resolved configuration |
| BIDS | Converted session data, events, and validator/audit reports |
| Preprocessing | Shared anatomy/registration, per-run NIfTI, phase receipts, and scheduling telemetry |
| Surface and GLM | LH/RH functional surfaces, GLMsingle models, and betas before and after smoothing |
| Beta and metadata | Session betas, global betas, condition summaries, trial metadata, and offset metadata |
| QC and state | SQLite state, command JSONL, structured QC, self-contained HTML, and batch reports |

Outputs appear only after their corresponding mode has run. See
[State Recovery, Output Management, and Data Security](STANDARD_PROCESSING_PROTOCOL.md#9-状态恢复输出管理与数据安全)
for complete directories, filenames, shapes, and semantics.

## Documentation

[STANDARD_PROCESSING_PROTOCOL.md](STANDARD_PROCESSING_PROTOCOL.md) is the detailed,
executable specification and the source of truth for:

- Data, acquisition protocols, input naming, and configuration fields.
- Stages, queues, resources, shared registration, and failure behavior.
- Session/global designs, trials, condition IDs, and offsets.
- Surfaces, both GLM scopes, fallback behavior, betas, masks, and metadata.
- QC, manual review, state, fingerprints, recovery, outputs, and known limitations.

Additional release and implementation documents:

- [CHANGELOG](CHANGELOG.md): User-facing changes in the current candidate.
- [RELEASE_CHECKLIST](RELEASE_CHECKLIST.md): Code gates, scientific validation,
  privacy review, and publishing steps.
- [Cross-session dynamic queue implementation notes](docs/development/cross-session-dynamic-queue.md):
  Queue architecture, confirmed decisions, test matrix, and outstanding benchmarks.

Inspect the current CLI:

```bash
fmri-agent <COMMAND> --help
```

## Development and Issue Reports

Install development dependencies and run the checks:

```bash
python -m pip install -e '.[glm,dev]'
python -m ruff check .
python -m pytest
```

GitHub Actions runs the same baseline gates for `main`, `dev`, relevant pull
requests, and `v*` tags. It additionally verifies Python 3.9/3.12/3.14,
sdist/wheel builds, Twine metadata, and the installed CLI. The protected `main`
branch requires the aggregate `Release gate` check to succeed. A complete
release must still follow the [release checklist](RELEASE_CHECKLIST.md).

When reporting an issue, include a de-identified configuration, actual tool
versions, the run ID, relevant QC JSON, and the final command log entry. Do not
upload DICOM, NIfTI, design arrays, restricted paths, or other participant data.

## License

This project is licensed under the [MIT License](LICENSE).
