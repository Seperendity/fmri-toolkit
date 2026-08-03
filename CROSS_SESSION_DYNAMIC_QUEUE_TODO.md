# Cross-Session Dynamic Queue TODO

## Status

This document is the implementation contract for subject-level scheduling across
sessions. It separates execution scheduling from scientific modeling choices and
keeps the existing single-session pipeline as a compatibility path.

The first delivery target is preprocessing. GLM support must provide both:

- `single-session`: one independent GLMsingle model per selected session;
- `cross-session`: one GLMsingle model over all selected sessions, with explicit
  session indicators and cross-validation folds.

The GLM mode must be selected explicitly and persisted. It must never be inferred
from available files.

Implementation status as of 2026-07-30:

- preprocessing, runtime/state support, the rolling coordinator, and both GLM
  modes are implemented on `feat/cross-session-dynamic-queue`;
- preprocessing runs are durable `epi_ready`, `applywarp`, and `downsample`
  phases; native and downsampled registration are separate milestones;
- later-session volume preprocessing depends on shared anatomy and its own
  field map, not on registration; registration remains mandatory before surface
  projection and for a valid complete batch;
- commands publish durable PID/start-time activity records and validated tasks
  publish receipts, so a restarted coordinator waits for a matching live orphan
  before it validates outputs or retries the task;
- the full automated test suite passes;
- preparation recovery verifies recorded output stats and semantically validates
  anatomy and field-map images plus three-dimensional FreeSurfer brainmask and
  surface geometry, quarantining changed or invalid artifacts before rebuilding
  them;
- cross-session GLM holds an output-root lock from manifest initialization
  through recovery, fitting, smoothing, and export; a contending process exits
  without overwriting the active writer's batch report;
- the reviewed sub-04 global design passes both `generic` and
  `sub04-20260723` validation: shape `(81, 224, 1701)`, 5103 trials, nine
  sessions with run counts `[9, 12, 10, 9, 9, 9, 8, 6, 9]`, SHA-256
  `b93b0e8fe67625bfbc9524f12d5fb8ac14965f524db96bd5ffbbb87a9ee0b234`;
- the actual-onset sub-04 global design passes
  `sub04-20260723-actual-onsets` validation: the same shape and session run
  counts, 5101 trials, 79 runs with 63 events, two runs with 62 events, 1699
  conditions repeated three times, two conditions repeated twice, and two
  audited exclusions, SHA-256
  `9f0af77fd9462750f61cfb28af9ff6e02ee57cced30e2d46d72cd04cdc85339d`;
- real-data numerical equivalence and continued telemetry calibration remain
  Step 7 rollout work and are not represented as timing-sensitive CI tests.

## Goals

Build a batch-level, resource-aware coordinator that:

- snapshots all currently selected runs for one subject;
- maintains one global ready queue across every selected session;
- keeps at most 10 run tasks active by default;
- backfills a run slot immediately when a task finishes, without fixed ten-run
  barriers;
- prioritizes the `ses-01/run-01` critical path that produces shared
  registration;
- preserves isolated session logs, QC, state, and outputs;
- preserves shared `ses-01` anatomy, FreeSurfer geometry, and registration;
- supports deterministic resume, interruption, and dependency failures;
- bounds global CPU, memory, heavy-command, and IO pressure;
- preserves sequential scientific results and metadata ordering;
- supports both single-session and cross-session GLM execution.

## Non-Goals For The First Delivery

- Replacing the local executor with a cluster scheduler.
- Combining session-private BIDS roots into one shared BIDS dataset.
- Dynamically adding a newly discovered session to an already frozen plan.
- Changing preprocessing algorithms or scientific parameters.
- Running LH and RH GLMs concurrently before memory use is measured.

## Observed Baseline

- Host-visible logical CPUs: 96.
- Host memory: approximately 1.1 TiB.
- Available memory during the sub-04 run: approximately 922 GiB.
- Three live sub-04 `applywarp` processes on 2026-07-30 each used approximately
  35.2 GiB RSS and one logical CPU, approximately 105.7 GiB in aggregate.
- The default reservation therefore includes headroom above this observation.
- `execution.max_memory_gb` is recorded but is not a runtime limit.
- Batch planning currently creates session-private BIDS roots, logs, QC
  directories, and state databases. Only the subject preprocessing tree and
  registration outputs are shared.

Runtime limits must also respect CPU affinity and cgroup memory limits when
present; host-visible resources alone are not sufficient.

## Initial Execution Defaults

```yaml
batch_execution:
  max_session_prepare_workers: 2
  max_run_workers: 10
  max_heavy_workers: 10
  max_io_workers: 6
  applywarp_memory_gb: 48
  memory_budget_gb: 600
  memory_reserve_gb: 300
  glm_session_workers: 2
  resource_sample_interval_seconds: 5
```

These are operational defaults, not scientific protocol constants.

`max_session_prepare_workers` limits conversion, validation, and field-map
preparation and is enforced by a separate bounded executor. It does not limit
how many prepared sessions can contribute ready runs to the global run queue.
The default is two preparation workers.

`max_run_workers` is also clamped to the process CPU affinity. A configured
value of 10 therefore never creates 10 run workers inside a smaller cpuset.

The effective memory admission limit is the stricter of the configured memory
budget and available host/cgroup memory minus the configured reserve. Preflight
must fail instead of waiting forever when one task estimate cannot fit. The
default `applywarp` reservation is 48 GiB after observing approximately 35.2 GiB
RSS per process; telemetry remains the source for future calibration.

## Immutable Execution Plans

Preprocessing and GLM use separate immutable plans.

### Preprocessing plan

Write `batch_preprocess_plan.json` atomically before dispatch. It contains:

- schema version and content-addressed `plan_id`;
- batch path and batch content fingerprint;
- subject and chronological session order;
- requested sessions and dependency-only sessions;
- reviewed selected runs, without auto-shrinking from discovered outputs;
- content identities for each config and run manifest;
- a raw source-directory inventory and fingerprint for every included session;
- deterministic expected BIDS BOLD/sidecar paths and generated prerequisite
  paths as planned outputs, not as pre-existing input identities;
- exact output ownership for shared and session-private files;
- task dependency edges;
- configured batch-execution policy and CLI overrides;
- implementation and toolchain fingerprints.

Volatile observations such as `MemAvailable`, cgroup current use, CPU affinity,
and effective limits are resolved on every launch and written to the runtime
report. They are deliberately excluded from the content-addressed plan identity.

Resume reuses the same plan. Config drift, changed run selection, or newly added
sessions require a new plan and must not silently mutate an existing execution.

The subject lock is acquired before the plan is written. No preparation task,
SQLite initialization, conversion, or generated-output mutation may occur until
the plan has been written or matched against the existing immutable plan.

### GLM plans

Write a mode-specific plan atomically before any GLM starts:

- `batch_glm_sessions_plan.json` for independent single-session models;
- `batch_glm_cross_session_plan.json` for one cross-session model.

Both plans freeze chronological run and trial ordering. A preprocessing failure
must never be reinterpreted as a session with zero trials or fewer planned runs.

## Task DAG

Dependencies are explicit task edges, not file-polling behavior.

```text
frozen plan under subject lock
        |
        +-> prepare_shared_anatomy
                 |
                 +-> prepare_session_fieldmap:<session>
                 |        |
                 |        +-> run:epi_ready -> run:applywarp -> run:downsample
                 |                                            |
                 |                                            +-> session final
                 |
                 +-> freesurfer_prepare

ses-01/run-01:epi_ready + freesurfer_prepare
        |
        +-> prepare_native_registration

ses-01/run-01:downsample + freesurfer_prepare
        |
        +-> prepare_downsampled_registration

native + downsampled registration
        |
        +-> later surface projection (not later volume preprocessing)
```

`ses-01/run-01:epi_ready` is admitted with critical priority because it opens
the native-registration path. Other `ses-01` runs and prepared later-session
runs may execute while either registration milestone is pending.

Native registration consumes the existing one-volume `epi_reg` output;
downsampled registration consumes the final downsampled 4D image. This split
changes task boundaries only and deliberately preserves the existing `epi_reg`
prefix, final `applywarp` target, registration filenames, and command arguments.

Later-session volume preprocessing becomes ready after shared anatomy and its
own field map. It does not wait for registration. Surface projection still
requires registration, and a registration failure leaves completed volume
outputs intact but makes the complete batch report invalid.

FreeSurfer preparation is subject-level: `existing` validates geometry once,
`recon_all` permits exactly one writer, and later tasks consume the result as
read-only input.

Preparation tasks are first-class coordinator tasks, not a serial preflight.
After shared anatomy completes, the two-worker preparation pool prioritizes the
`ses-01` field map and FreeSurfer, then admits later sessions chronologically.
`ses-01` runs start as soon as their field map is ready while FreeSurfer and
later-session preparation continue. Each later session joins the global run
queue immediately after its own field map is ready.

## Conversion And Validation

Current batch configs use session-private BIDS roots. Conversion, internal and
official BIDS validation, and DICOM/BIDS audit execute inside each session's
preparation task, bounded by `max_session_prepare_workers`.

Preflight rejects identical `bids_dir`, `qc_dir`, `logs_dir`, or `state_db`
paths across included sessions. Generated BIDS paths are frozen in the plan but
are not required to exist before dispatch. Each preparation worker validates its
session-private BIDS dataset before publishing the field-map prerequisite.

Shared-root staging and atomic merge remain a later enhancement and are not
required for the dynamic run queue.

## Global Dynamic Run Queue

`preprocess_run` is a reusable run task with `complete`, `epi_ready`, `applywarp`,
and `downsample` modes. The existing `preprocess_func` remains the single-session
compatibility wrapper, and its `complete` mode preserves the exact legacy
command sequence and output names.

The batch coordinator dispatches phase tasks directly. It never launches
multiple session-level executors, because nested `max_parallel_runs` values
would multiply global concurrency.

Scheduling rules:

- dependency-blocked and resource-deferred phases stay outside the executor;
- at most `max_run_workers` run phases are submitted or running;
- one replacement is dispatched immediately after any future resolves;
- select sessions with stable chronological round-robin fairness;
- preserve phase dependencies and ascending run order within a session;
- prioritize shared prerequisites and `ses-01/run-01:epi_ready`;
- prevent starvation when sessions become ready at different times;
- record dependency and resource wait reasons;
- hold a resource lease for the full phase, including orphan adoption;
- serialize only shared writers, not unrelated session work.

Run task payloads contain:

```text
plan_id, task_id, task_signature, subject, session, run, phase,
input BOLD and sidecar, prerequisite task IDs, phase-owned output paths,
attempt, cancellation token, resource policy, activity path, and receipt path
```

The reproducibility contract covers the frozen plan and scientific outputs, not
an identical wall-clock start order across machines.

## Resource Admission And Telemetry

A run changes resource class while it executes. Each batch run is split into
scheduler-visible phases so admission occurs before executor submission, not in
an already occupied worker.

The coordinator uses one resource manager for atomic admission. A phase that
cannot be admitted remains in the global queue. Centrally leased run phases
disable duplicate command-level admission; preparation, registration, and the
standalone compatibility wrapper retain command-level admission where needed.

| Class | Commands | Phase accounting |
|---|---|---|
| light | metadata and small-file validation | prepare token |
| cpu | `slicetimer`, `mcflirt`, `epi_reg` | run token |
| heavy | `applywarp` | run, heavy, IO tokens and 48 GiB |
| io-heavy | `mri_convert` | run, heavy, IO tokens and 8 GiB |
| shared | anatomy, FreeSurfer, registration writers | subject lock |

Admission jointly enforces run, heavy, IO, reserved-memory, system/cgroup
reserve, and shutdown state. Account for library thread variables including
`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, and
`ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS`.

Telemetry is runtime foundation work, not a final optional step:

- sample each child process tree every five seconds;
- record PID identity, CPU, RSS, IO, argv, session, run, phase, and held tokens;
- send samples through one writer instead of concurrent JSONL appends;
- atomically publish current-command activity per task for crash recovery;
- summarize peaks and percentiles in QC;
- retain estimated versus observed memory for recalibration.

Admission limits reserved memory. Only cgroups or an equivalent runtime can
provide a hard RSS limit; reports must not call reservation accounting a hard
physical-memory guarantee.

## State, Outputs, And Resume

For the first implementation:

- retain session-private `state.sqlite` databases;
- store shared prerequisite state in the `ses-01` database;
- let only the coordinator thread own and write `StateStore` connections;
- let workers execute commands and return structured results;
- derive batch reports from frozen plans and task state;
- avoid a second authoritative batch SQLite database.

Stable task IDs include:

```text
prepare_shared_anatomy:<subject>
prepare_session_fieldmap:<subject>:<session>
freesurfer_prepare:<subject>
preprocess_func:<subject>:<session>:run-<run>:epi_ready
preprocess_func:<subject>:<session>:run-<run>:applywarp
preprocess_func:<subject>:<session>:run-<run>:downsample
prepare_native_registration:<subject>
prepare_downsampled_registration:<subject>
preprocess_func:<subject>:<session>
```

Required states are:

```text
pending, ready, running, completed, failed,
blocked_dependency, interrupted, stale
```

State and reports distinguish failed work from work that never ran because a
prerequisite failed.

Task signatures derive from the frozen plan. The plan hashes configs, run
manifests, implementation, and toolchain state; inventories raw source files;
and records generated BIDS/prerequisite paths as planned outputs.

Every managed command atomically publishes its host, PID, kernel start ticks,
exact argv, task ID, and task signature. After semantic output validation, the
worker writes an atomic task receipt containing the exact output list, sizes,
and nanosecond mtimes before returning to the coordinator. Only the coordinator
then records completion in SQLite.

Recovery of committed state checks recorded output stats and semantic
NIfTI/sidecar validation. Preparation recovery loads every anatomy/field-map
image and validates a three-dimensional FreeSurfer brainmask plus surface
geometry. A valid uncommitted phase output can be recovered after the crash
window; receipt verification is reported when an exact receipt is present.
Changed or invalid task-owned artifacts are quarantined before rebuilding rather
than trusted by presence or nonzero size.

When a committed run or registration phase changes, that phase and only its
transitive DAG descendants are invalidated; valid ancestor phases remain
reusable.

Before committing a run or preparation task:

- write task-owned outputs to an attempt location when supported;
- validate every image can load;
- validate shape, volume count, affine, finite values, and required sidecars;
- validate FreeSurfer coordinate/face topology for required surfaces;
- atomically promote or mark the completed output set;
- remove or quarantine only task-owned partial outputs on retry;
- write the task receipt atomically before the worker returns;
- let only the coordinator record semantic validation and completion in SQLite.

The aggregate `preprocess_func` record completes only after every selected run
validates.

## Process Lifecycle And Locking

Refactor `CommandRunner` from uninterruptible `subprocess.run` to managed
`Popen` processes:

- start each external command in a new process group;
- retain process handles for telemetry and cancellation;
- stop new dispatch on SIGINT/SIGTERM;
- terminate the group, wait a grace period, then kill if needed;
- drain worker results and mark unconfirmed tasks `interrupted`;
- write state and reports atomically before exit.

Future cancellation alone is not child-process cancellation.

On restart, the coordinator adopts only a same-host activity record whose PID,
kernel start ticks, exact argv, plan ID, task ID, and signature still match. It
waits without launching a duplicate, then validates the phase or retries it.
Commands started by an older build before activity records existed cannot be
adopted automatically: they may finish their current command, but they cannot
advance the new DAG or update coordinator state.

Use filesystem locks containing host, PID, plan ID, and start time. The
preprocessing lock rejects two coordinators targeting the same subject workdir.
A separate cross-session GLM lock is derived from the resolved output root and
rejects a second writer before it can read or mutate the analysis manifest.
Failure to acquire that lock is reported to the caller without rewriting the
shared batch report. Git worktrees isolate source trees, not runtime output
paths.

The preprocessing lock is reentrant for the owning coordinator and is held from
plan validation through preparation, state initialization, run dispatch, final
reports, and SQLite closure. The GLM output lock spans manifest initialization,
manifest recovery, both hemispheres, smoothing, and export. Preparation workers
execute commands and return results; only the coordinator thread mutates task
state.

## Failure And Retry Semantics

- Default preprocessing is fail-independent and continue.
- A failed ordinary run blocks its session aggregate and downstream GLM.
- Independent runs and sessions continue filling slots.
- Shared-anatomy failure blocks every dependent task.
- Shared-registration failure does not roll back or block later volume phases,
  but leaves surface projection unavailable and makes the complete batch report
  invalid.
- `--fail-fast` stops new dispatch and drains or cancels active work.
- Default `max_attempts` is 1.
- Automatic retry is limited to explicitly classified transient resource or
  interruption failures.
- Retry never changes plan, session order, selected runs, or GLM offsets.
- Reports include completed, failed, blocked, interrupted, stale, and pending
  tasks and sessions.

## GLM Execution Modes

GLM execution scope is a scientific choice separate from `surface_first` versus
`volume_first`.

### Single-session mode

Preserve current scientific behavior:

- fit one independent GLMsingle model per selected session;
- resolve chronological prefix-session trial counts before dispatch;
- freeze `start_stim_idx` and `end_stim_idx` in the plan;
- run at most `glm_session_workers` session workflows concurrently;
- keep LH and RH sequential initially;
- isolate session outputs, state, logs, and QC;
- let only the coordinator write `batch_glm_sessions.json`;
- preserve chronological result order regardless of completion order.

`run-glm-sessions` remains the backward-compatible CLI.

### Cross-session mode

Cross-session mode is one scientific model, not parallel independent models:

- require one supplied, reviewed global design covering every selected run;
- map every global design run index to subject, session, and acquired run;
- persist condition IDs, trial metadata, session indicators, and CV folds;
- validate every input before starting either hemisphere;
- require all planned inputs and never silently drop a failed run/session;
- fit LH and RH sequentially initially;
- reject concurrent writers to the same resolved output root;
- resume a hemisphere only when Type-D and `DESIGNINFO.npy` SHA-256 identities
  match the schema-3 manifest; quarantine mismatches before recomputation;
- tie raw and smoothed surface-beta identities to the current Type-D hash;
- split exported betas by frozen offsets without changing global trial order;
- write an atomic analysis manifest and `batch_glm_cross_session.json`;
- keep experiment-specific invariants outside the generic coordinator.

The batch command resolves each session input from
`<outputs.surface_dir>/functional/<subject>/<session>/run-XX`, so it supports
the existing session-private surface roots without staging or copying files.
Cross-session outputs default to
`<batch workdir>/glm_cross_session/<subject>`, separate from single-session
outputs. The default profile is `generic`; `sub04-20260723` enables the fixed
81-run/224-TR/1701-condition, 5103-trial planned-design checks.
`sub04-20260723-actual-onsets` keeps the same acquisition geometry and mask
checks while requiring the reviewed 5101-trial repetition and exclusion
distribution.

The default CV policy is leave-one-session-out with at least two sessions. A
one-session request uses single-session mode.

### Shared GLM contract

Both modes record mode, plan ID, run/trial order, input/design fingerprints,
GLMsingle options and versions, random seed, model source, hemisphere recovery,
session offsets, output shapes, metadata, and failures.

The two modes are scientifically different. They use distinct output roots and
manifests and must never overwrite each other.

## Proposed CLI

Rolling ten-run preprocessing:

```bash
fmri-agent run-preprocess-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions all \
  --max-run-workers 10 \
  --max-heavy-workers 10 \
  --memory-budget-gb 600
```

Independent single-session GLMs:

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-04 \
  --sessions 01,02,03,04,05,06,07,08,09 \
  --max-parallel-sessions 2
```

One cross-session GLM:

```bash
fmri-agent run-glm-cross-session \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-04 \
  --sessions 01,02,03,04,05,06,07,08,09 \
  --global-design <GLOBAL_DESIGN.npy> \
  --profile sub04-20260723-actual-onsets
```

CLI overrides take precedence over batch defaults. The configured policy is
stored in the immutable plan; volatile observations and effective live limits
are stored only in runtime reports.

## Implementation Checklist

### Step 0: Freeze schemas and interfaces

- [x] Define preprocessing and both GLM plan schemas.
- [x] Define task states and legal transitions.
- [x] Define scheduler, resource manager, and worker-result interfaces.
- [x] Define atomic report and output-validation contracts.
- [x] Record the confirmed scientific decisions below.

### Step 1: Extract preprocessing tasks

Files: `fmri_pipeline/stages.py`, `tests/test_stages.py`.

- [x] Extract `preprocess_run` without changing commands or outputs.
- [x] Split batch runs into durable `epi_ready`, `applywarp`, and `downsample` phases.
- [x] Split native and downsampled registration milestones from `ses-01/run-01`.
- [x] Preserve legacy output filenames, command arguments, and complete-mode order.
- [x] Separate shared anatomy from session field-map ownership.
- [x] Retain the single-session `preprocess_func` wrapper.
- [x] Always use unique per-run command logs.
- [x] Add semantic run-output validation.
- [x] Prove existing single-session command order remains unchanged.

### Step 2: Add process control, resources, and telemetry

Files: `fmri_pipeline/commands.py`, new runtime/resource module, tests.

- [x] Add managed process groups and cancellation.
- [x] Add atomic resource admission before run-phase executor submission.
- [x] Keep resource-deferred phases outside the executor.
- [x] Add cgroup/affinity-aware discovery.
- [x] Add coordinator-owned telemetry.
- [x] Reject impossible budgets during preflight.

### Step 3: Extend state and recovery

Files: `fmri_pipeline/state.py`, stage/state tests.

- [x] Add task states with backward-compatible migration.
- [x] Keep SQLite writes on the coordinator thread.
- [x] Add run signatures and validation records.
- [x] Recover stale running tasks as interrupted/stale.
- [x] Add atomic JSON/report helpers.
- [x] Test recovery of an uncommitted running task as interrupted.
- [x] Publish durable command activity and task completion receipts.
- [x] Adopt a matching live orphan before validation or retry.

### Step 4: Add the preprocessing coordinator

Files: `fmri_pipeline/preprocess_batch.py`, `fmri_pipeline/scheduler.py`,
`fmri_pipeline/cli.py`, tests.

- [x] Persist the immutable preprocessing plan.
- [x] Add subject/workdir locking.
- [x] Implement explicit prerequisites and round-robin scheduling.
- [x] Let later-session volume phases proceed before shared registration.
- [x] Enforce run, heavy, IO, and memory limits.
- [x] Prevent nested per-session executors.
- [x] Aggregate run results into session records.
- [x] Support fail-independent, fail-fast, interruption, and resume.
- [x] Retain sequential compatibility mode.

### Step 5: Coordinate single-session GLMs

- [x] Persist offsets before dispatch.
- [x] Dispatch at most `glm_session_workers` workflows.
- [x] Preserve chronological report order and one report writer.
- [x] Block sessions with missing planned runs.
- [x] Preserve worker-count-1 behavior.

### Step 6: Integrate generic cross-session GLM

- [x] Separate generic execution from fixed sub-04 checks.
- [x] Require a supplied, reviewed global design artifact.
- [x] Validate run metadata and leave-one-session-out folds.
- [x] Use distinct outputs and an atomic manifest.
- [x] Resume validated hemisphere outputs.
- [x] Export global and per-session beta views.

### Step 7: Benchmark and document

- [ ] Compare sequential and rolling-10 preprocessing.
- [ ] Measure wall time, CPU, RSS, reserved memory, IO, and failures.
- [ ] Compare NIfTI arrays, shape, affine, headers, and finite values; use byte
  hashes only where compression is stable.
- [ ] Confirm identical metadata indices and run/trial ordering.
- [ ] Benchmark both GLM modes separately.

## Test Matrix

### Queue and dependencies

- [x] One session with fewer runs than workers.
- [ ] Ten sessions with mixed run counts.
- [x] All ready sessions contribute even with two prepare workers.
- [x] Different readiness times do not cause starvation.
- [x] `ses-01/run-01` receives critical-path priority.
- [x] Later-session volume phases can start before registration completes.
- [x] Registration failure preserves later volume outputs but invalidates the batch.
- [x] One ordinary run fails while independent sessions continue.
- [x] Nested executors cannot exceed the global limit.
- [x] Two coordinators cannot target one workdir.

### Resources, state, and interruption

- [x] Run, heavy, IO, and reserved-memory limits hold.
- [x] Impossible memory estimates fail preflight.
- [x] Wait reasons identify the blocking resource.
- [ ] SIGINT terminates a heavy command process tree.
- [x] Resume schedules only incomplete/stale work.
- [x] Telemetry has one writer and valid JSONL.
- [x] New sessions do not mutate an existing plan.
- [x] Config/run drift requires a new plan.
- [x] Partial/corrupt run and preparation outputs are not reusable.
- [x] Crash/orphan recovery waits without duplicate execution and writes a receipt.
- [x] Out-of-order completion preserves report order.

### GLM

- [x] Single-session mode supports one or multiple selected sessions.
- [x] Worker count 1 matches existing behavior.
- [x] Single-session failures never shift later offsets.
- [x] Cross-session mode rejects missing inputs.
- [x] Global metadata maps every run exactly once.
- [x] CV folds cover runs without overlap.
- [x] Hemisphere recovery validates identity.
- [x] Beta splitting preserves global trial order.
- [x] Single-session and cross-session outputs cannot collide.
- [x] Concurrent cross-session writers to one output root are rejected.
- [x] Lock contention does not overwrite an existing cross-session batch report.

## Acceptance Criteria

- Plans are immutable and content-addressed.
- Every ready session can contribute to the run pool.
- Active run phases never exceed 10 by default.
- Resource reservations never exceed resolved limits.
- Shared artifacts and batch reports have one writer.
- Worker threads never write SQLite directly.
- One cross-session output root has exactly one manifest/output writer.
- Interruption terminates owned child process groups.
- Dependency failures are not reported as completed/zero-trial sessions.
- Resume schedules only incomplete, interrupted, requested-failed, or stale work.
- Invalid outputs are never reused.
- Functional outputs match sequential numerical results.
- Metadata indices and offsets match sequential execution.
- Single-session GLM remains backward compatible.
- Cross-session GLM has an explicit global design and distinct outputs.

Performance evidence is recorded separately and is not a timing-sensitive CI
gate.

## Rollout

1. Track this contract and record a clean baseline.
2. Add process telemetry to sequential execution.
3. Extract run and registration tasks without changing scheduling.
4. Add run-level state and validation.
5. Enable a rolling queue with two workers and compare outputs.
6. Raise the rolling limit to 10 and calibrate defaults.
7. Enable single-session GLM coordination with one, then two workers.
8. Integrate cross-session GLM under a separate explicit command.
9. Retain sequential preprocessing and single-session GLM compatibility.

## Git Worktree Delivery Plan

Implementation is isolated in
`/cy/code/fmri-toolkit-cross-session-queue` on
`feat/cross-session-dynamic-queue`, based on the committed planning contract.
All feature code, tests, and this updated contract are committed there; the
original worktree is not used for implementation changes.

One integrated feature branch is intentional because preparation tasks, runtime
state, CLI plans, and both GLM modes share interfaces and recovery contracts.
A future equivalence/resource benchmark may use another worktree, but worktrees
must never run concurrently against the same subject output directory. The
subject lock protects runtime outputs; source-tree isolation alone does not.

## Confirmed Decisions

The recommended choices below were confirmed on 2026-07-29; the registration,
recovery, resource-admission, and output-naming refinements were confirmed on
2026-07-30.

1. Cross-session design source.
   - Chosen: require one reviewed global design artifact containing design,
     condition IDs, run/trial metadata, session indicators, and CV folds.
   - Alternative: build it from per-session designs, which requires an explicit
     cross-session condition-identity mapping.
2. Cross-session generality.
   - Chosen: generic support for arbitrary reviewed subjects/session counts,
     with fixed sub-04 checks as an optional experiment profile.
   - Alternative: support only the current fixed sub-04 experiment initially.
3. Missing-run policy.
   - Chosen: fail cross-session preflight when any planned input is missing;
     changed selection requires a new reviewed plan/design.
   - Alternative: explicit exclusions that generate a new plan, never silent
     shrinking.
4. Registration policy.
   - Chosen: later-session volume preprocessing waits for shared anatomy and its
     own field map, not registration. Surface projection still requires both
     registration milestones; registration failure keeps the batch invalid.
5. Hemisphere scheduling.
   - Chosen: keep LH and RH sequential until telemetry supports concurrency.
6. Preparation scheduling.
   - Chosen: preparation is part of the coordinator DAG, uses two workers by
     default, prioritizes the `ses-01` critical path, and releases each later
     session as soon as shared anatomy and its own field map are ready.
7. GLM recovery trust.
   - Chosen: trust only schema-2 manifest content identities; quarantine and
     recompute Type-D, design-info, raw, or smoothed outputs on mismatch.
8. Preprocessing output naming.
   - Chosen: preserve the existing `epi_reg` prefix, final `applywarp` target,
     registration filenames, and command arguments; only task boundaries change.

## Deferred Decisions

- Shared BIDS staging and atomic merge.
- Hard cgroup enforcement versus admission-only memory control.
- Real-data numerical equivalence for the relaxed volume scheduling policy.
- Concurrent hemispheres after benchmark evidence.
- External scheduler support.
