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
- One `applywarp` used approximately 25 GiB RSS and one logical CPU.
- Eight concurrent `applywarp` processes used approximately 200 GiB.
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
  applywarp_memory_gb: 32
  memory_budget_gb: 600
  memory_reserve_gb: 300
  glm_session_workers: 2
  resource_sample_interval_seconds: 5
```

These are operational defaults, not scientific protocol constants.

`max_session_prepare_workers` limits conversion, validation, and field-map
preparation. It must not limit how many sessions can contribute ready runs to
the global run queue.

The effective memory admission limit is the stricter of the configured memory
budget and available host/cgroup memory minus the configured reserve. Preflight
must fail instead of waiting forever when one task estimate cannot fit. The
initial 32 GiB `applywarp` reservation must be recalibrated from telemetry.

## Immutable Execution Plans

Preprocessing and GLM use separate immutable plans.

### Preprocessing plan

Write `batch_preprocess_plan.json` atomically before dispatch. It contains:

- schema version and content-addressed `plan_id`;
- batch path and batch content fingerprint;
- subject and chronological session order;
- requested sessions and dependency-only sessions;
- reviewed selected runs, without auto-shrinking from discovered outputs;
- config and input fingerprints for every run;
- exact output ownership for shared and session-private files;
- task dependency edges;
- resolved resource limits and CLI overrides;
- implementation and toolchain fingerprints.

Resume reuses the same plan. Config drift, changed run selection, or newly added
sessions require a new plan and must not silently mutate an existing execution.

### GLM plans

Write a mode-specific plan atomically before any GLM starts:

- `batch_glm_sessions_plan.json` for independent single-session models;
- `batch_glm_cross_session_plan.json` for one cross-session model.

Both plans freeze chronological run and trial ordering. A preprocessing failure
must never be reinterpreted as a session with zero trials or fewer planned runs.

## Task DAG

Dependencies are explicit task edges, not file-polling behavior.

```text
ses-01 conversion/validation/audit
        |
        +-> prepare_shared_anatomy
        |        |
        |        +-> prepare_ses-01_fieldmap
        |                  |
        |                  +-> preprocess ses-01/run-01
        |                              |
        |                              +-> prepare_shared_registration
        |
other session conversion/validation/audit
        |
        +-> prepare_session_fieldmap

shared registration + session fieldmap
        |
        +-> every eligible later-session preprocess_run task

all selected runs for one session
        |
        +-> finalize_preprocess_session
```

`ses-01/run-01` is the first admitted preprocessing run because it is on the
shared-registration critical path. Other `ses-01` runs may execute while
registration is prepared.

Later-session functional preprocessing commands do not consume registration
directly; surface projection does. The first delivery retains the existing
registration-before-later-session-preprocessing barrier as a compatibility
policy. Relaxing it requires a separate equivalence benchmark and protocol
decision.

FreeSurfer preparation is subject-level: `existing` validates geometry once,
`recon_all` permits exactly one writer, and later tasks consume the result as
read-only input.

## Conversion And Validation

Current batch configs use session-private BIDS roots. Sequential conversion is a
conservative first rollout, but the implementation must not claim that current
sessions all write one shared BIDS root.

Before concurrent conversion is allowed:

- resolve final and temporary output paths;
- reject output collisions during preflight;
- verify temporary-directory behavior of the installed `dcm2bids` version;
- serialize any genuinely shared dataset metadata;
- validate each session-private BIDS dataset according to the current layout.

Shared-root staging and atomic merge remain a later enhancement and are not
required for the dynamic run queue.

## Global Dynamic Run Queue

Extract nested `preprocess_func.process_run` into a reusable `preprocess_run`
task. The existing `preprocess_func` remains a single-session compatibility
wrapper.

The batch coordinator calls `preprocess_run` directly. It must not launch
multiple session-level executors because nested `max_parallel_runs` values would
multiply global concurrency.

Scheduling rules:

- blocked tasks stay outside the executor and consume no worker slots;
- at most `max_run_workers` run tasks are submitted or running;
- one replacement is dispatched immediately after any future resolves;
- select sessions with stable chronological round-robin fairness;
- preserve ascending run order within a session;
- prioritize shared prerequisites and `ses-01/run-01`;
- prevent starvation when sessions become ready at different times;
- record why a pending task cannot run;
- serialize only shared writers, not unrelated session work.

Run task payloads contain:

```text
plan_id, task_id, subject, session, run, config snapshot,
input BOLD and sidecar, prerequisite task IDs, output paths,
attempt, cancellation token, and command-level resource policy
```

The reproducibility contract covers the frozen plan and scientific outputs, not
an identical wall-clock start order across machines.

## Resource Admission And Telemetry

A run changes resource class while it executes. Admission belongs at command
boundaries, not as one fixed class on a run queue item.

Use one resource manager with atomic admission decisions. Do not acquire
independent semaphores in different orders.

| Class | Commands | Initial accounting |
|---|---|---|
| light | metadata and small-file validation | prepare token |
| cpu | `slicetimer`, `mcflirt`, `epi_reg` | run token |
| heavy | `applywarp` | run, heavy, IO tokens and 32 GiB |
| io-heavy | `mri_convert` | run, heavy, IO tokens and measured memory |
| shared | anatomy, FreeSurfer, registration writers | subject lock |

Admission jointly enforces run, heavy, IO, reserved-memory, system/cgroup
reserve, and shutdown state. Account for library thread variables including
`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, and
`ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS`.

Telemetry is runtime foundation work, not a final optional step:

- sample each child process tree every five seconds;
- record PID identity, CPU, RSS, IO, command, session, run, and held tokens;
- send samples through one writer instead of concurrent JSONL appends;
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
preprocess_func:<subject>:<session>:run-<run>
prepare_shared_registration:<subject>
preprocess_func:<subject>:<session>
```

Required states are:

```text
pending, ready, running, completed, failed,
blocked_dependency, interrupted, stale
```

State and reports distinguish failed work from work that never ran because a
prerequisite failed.

Run signatures cover config, BOLD and sidecar identity, fixed slice-timing
content, shared inputs, implementation, toolchain, and expected outputs. Size
and modification time alone are insufficient.

Before committing a run:

- write task-owned outputs to an attempt location when supported;
- validate every NIfTI can load;
- validate shape, volume count, affine, finite values, and required sidecars;
- atomically promote or mark the completed output set;
- remove or quarantine only task-owned partial outputs on retry;
- record semantic validation in task state.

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

Use a filesystem lock containing host, PID, plan ID, and start time to reject two
coordinators targeting the same subject workdir. Git worktrees isolate source
trees, not runtime output paths.

## Failure And Retry Semantics

- Default preprocessing is fail-independent and continue.
- A failed ordinary run blocks its session aggregate and downstream GLM.
- Independent runs and sessions continue filling slots.
- Shared-anatomy failure blocks every dependent task.
- Shared-registration failure blocks later-session tasks under the initial
  compatibility policy.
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

- load or build one frozen global design covering every selected run;
- map every global design run index to subject, session, and acquired run;
- persist condition IDs, trial metadata, session indicators, and CV folds;
- validate every input before starting either hemisphere;
- require all planned inputs and never silently drop a failed run/session;
- fit LH and RH sequentially initially;
- resume a validated completed hemisphere without refitting it;
- split exported betas by frozen offsets without changing global trial order;
- write an atomic analysis manifest and `batch_glm_cross_session.json`;
- keep experiment-specific invariants outside the generic coordinator.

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
  --sessions 01,02,03,04,05,06,07,08,09,10 \
  --max-parallel-sessions 2
```

One cross-session GLM:

```bash
fmri-agent run-glm-cross-session \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-04 \
  --sessions 01,02,03,04,05,06,07,08,09,10 \
  --global-design <GLOBAL_DESIGN.npy>
```

CLI overrides take precedence over batch defaults. Resolved values are stored in
the immutable plan.

## Implementation Checklist

### Step 0: Freeze schemas and interfaces

- [ ] Define preprocessing and both GLM plan schemas.
- [ ] Define task states and legal transitions.
- [ ] Define scheduler, resource manager, and worker-result interfaces.
- [ ] Define atomic report and output-validation contracts.
- [ ] Record the confirmed scientific decisions below.

### Step 1: Extract preprocessing tasks

Files: `fmri_pipeline/stages.py`, `tests/test_stages.py`.

- [ ] Extract `preprocess_run` without changing commands or outputs.
- [ ] Extract `prepare_shared_registration` from `ses-01/run-01`.
- [ ] Separate shared anatomy from session field-map ownership.
- [ ] Retain the single-session `preprocess_func` wrapper.
- [ ] Always use unique per-run command logs.
- [ ] Add semantic run-output validation.
- [ ] Prove existing single-session command order remains unchanged.

### Step 2: Add process control, resources, and telemetry

Files: `fmri_pipeline/commands.py`, new runtime/resource module, tests.

- [ ] Add managed process groups and cancellation.
- [ ] Add atomic resource admission.
- [ ] Add cgroup/affinity-aware discovery.
- [ ] Add coordinator-owned telemetry.
- [ ] Reject impossible budgets during preflight.

### Step 3: Extend state and recovery

Files: `fmri_pipeline/state.py`, stage/state tests.

- [ ] Add task states with backward-compatible migration.
- [ ] Keep SQLite writes on the coordinator thread.
- [ ] Add run signatures and validation records.
- [ ] Recover stale running tasks as interrupted/stale.
- [ ] Add atomic JSON/report helpers.
- [ ] Test a crash between command completion and state commit.

### Step 4: Add the preprocessing coordinator

Files: `fmri_pipeline/batch.py`, new scheduler module,
`fmri_pipeline/orchestrator.py`, `fmri_pipeline/cli.py`, tests.

- [ ] Persist the immutable preprocessing plan.
- [ ] Add subject/workdir locking.
- [ ] Implement explicit prerequisites and round-robin scheduling.
- [ ] Enforce run, heavy, IO, and memory limits.
- [ ] Prevent nested per-session executors.
- [ ] Aggregate run results into session records.
- [ ] Support fail-independent, fail-fast, interruption, and resume.
- [ ] Retain sequential compatibility mode.

### Step 5: Coordinate single-session GLMs

- [ ] Persist offsets before dispatch.
- [ ] Dispatch at most `glm_session_workers` workflows.
- [ ] Preserve chronological report order and one report writer.
- [ ] Block sessions with missing planned runs.
- [ ] Preserve worker-count-1 behavior.

### Step 6: Integrate generic cross-session GLM

- [ ] Separate generic execution from fixed sub-04 checks.
- [ ] Confirm whether global design is supplied or built.
- [ ] Validate run metadata and leave-one-session-out folds.
- [ ] Use distinct outputs and an atomic manifest.
- [ ] Resume validated hemisphere outputs.
- [ ] Export global and per-session beta views.

### Step 7: Benchmark and document

- [ ] Compare sequential and rolling-10 preprocessing.
- [ ] Measure wall time, CPU, RSS, reserved memory, IO, and failures.
- [ ] Compare NIfTI arrays, shape, affine, headers, and finite values; use byte
  hashes only where compression is stable.
- [ ] Confirm identical metadata indices and run/trial ordering.
- [ ] Benchmark both GLM modes separately.

## Test Matrix

### Queue and dependencies

- [ ] One session with fewer runs than workers.
- [ ] Ten sessions with mixed run counts.
- [ ] All ready sessions contribute even with two prepare workers.
- [ ] Different readiness times do not cause starvation.
- [ ] `ses-01/run-01` receives critical-path priority.
- [ ] Shared-registration failure blocks later dependencies.
- [ ] One ordinary run fails while independent sessions continue.
- [ ] Nested executors cannot exceed the global limit.
- [ ] Two coordinators cannot target one workdir.

### Resources, state, and interruption

- [ ] Run, heavy, IO, and reserved-memory limits hold.
- [ ] Impossible memory estimates fail preflight.
- [ ] Wait reasons identify the blocking resource.
- [ ] SIGINT terminates a heavy command process tree.
- [ ] Resume schedules only incomplete/stale work.
- [ ] Telemetry has one writer and valid JSONL.
- [ ] New sessions do not mutate an existing plan.
- [ ] Config/run drift requires a new plan.
- [ ] Partial/corrupt NIfTI outputs are not reusable.
- [ ] Crash after output creation recovers safely.
- [ ] Out-of-order completion preserves report order.

### GLM

- [ ] Single-session mode supports one or multiple selected sessions.
- [ ] Worker count 1 matches existing behavior.
- [ ] Single-session failures never shift later offsets.
- [ ] Cross-session mode rejects missing inputs.
- [ ] Global metadata maps every run exactly once.
- [ ] CV folds cover runs without overlap.
- [ ] Hemisphere recovery validates identity.
- [ ] Beta splitting preserves global trial order.
- [ ] Single-session and cross-session outputs cannot collide.

## Acceptance Criteria

- Plans are immutable and content-addressed.
- Every ready session can contribute to the run pool.
- Active run tasks never exceed 10 by default.
- Resource reservations never exceed resolved limits.
- Shared artifacts and batch reports have one writer.
- Worker threads never write SQLite directly.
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

Use a clean committed integration base. Worktrees isolate source but must not run
simultaneously against the same subject output directory.

1. `feat/dynamic-queue-core`: task extraction, dependencies, validators.
2. `feat/dynamic-queue-runtime`: process control, resources, telemetry, state.
3. Integrate core and runtime.
4. `feat/dynamic-queue-coordinator`: plans, scheduler, CLI, locking, resume.
5. `feat/dynamic-queue-glm-single`: independent session models.
6. `feat/dynamic-queue-glm-cross`: generic cross-session model.
7. `feat/dynamic-queue-benchmark`: equivalence and documentation.

Core and runtime may proceed in parallel only after interfaces are frozen. The
coordinator starts from their integrated result. The two GLM branches use a
pre-agreed shared API and distinct output paths.

## Decisions Requiring Confirmation

Preprocessing core work can begin with the recommended defaults. GLM integration
must not finalize until these choices are confirmed.

1. Cross-session design source.
   - Recommended: require one reviewed global design artifact containing design,
     condition IDs, run/trial metadata, session indicators, and CV folds.
   - Alternative: build it from per-session designs, which requires an explicit
     cross-session condition-identity mapping.
2. Cross-session generality.
   - Recommended: generic support for arbitrary reviewed subjects/session counts,
     with fixed sub-04 checks as an optional experiment profile.
   - Alternative: support only the current fixed sub-04 experiment initially.
3. Missing-run policy.
   - Recommended: fail cross-session preflight when any planned input is missing;
     changed selection requires a new reviewed plan/design.
   - Alternative: explicit exclusions that generate a new plan, never silent
     shrinking.
4. Registration policy.
   - Recommended: preserve the current later-session barrier initially, then
     benchmark a relaxed data-dependency-only policy separately.
5. Hemisphere scheduling.
   - Recommended: keep LH and RH sequential until telemetry supports concurrency.

## Deferred Decisions

- Concurrent conversion after temporary-path verification.
- Shared BIDS staging and atomic merge.
- Hard cgroup enforcement versus admission-only memory control.
- Relaxing the compatibility registration barrier.
- Concurrent hemispheres after benchmark evidence.
- External scheduler support.
