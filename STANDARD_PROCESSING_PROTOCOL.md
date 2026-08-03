# fMRI 标准处理协议（DICOM -> BIDS -> Surface GLM -> masked beta）

本文档是 `fmri-toolkit` 当前实现的详细执行规范。README 只提供项目入口和最短主
流程；数据要求、配置、阶段语义、科学约束、恢复方式、QC 和输出契约以本文档为准。

文中的“必须”“拒绝”和“自动”描述当前代码会执行的检查。“建议”和“人工审核”是
操作要求，不代表程序已经实现自动科学判定。本文档不把历史样本参数推广为新实验的
通用规则。

## 1. 适用范围与非目标

当前实现面向一个 subject、一个或多个按采集时间排序的视觉任务 fMRI session：

- 从 DICOM 发现、生成配置并转换到 BIDS。
- 复用 `ses-01` 的 T1、FreeSurfer anatomy 和 subject 级 registration。
- 通过一个跨 session 滚动队列预处理所有 selected runs。
- 在 `fsaverage5` 上运行独立 session GLM，或使用外部 global design 运行一个统一的
  cross-session GLM。
- 导出 single-trial beta、condition 汇总、metadata、状态和 QC 记录。

下列内容不是当前自动化能力：

- 根据匿名目录名猜测 subject 身份或 FreeSurfer subject。
- 自动生成或审核 global design 的科学含义。
- 自动决定应排除哪些 run、trial、condition 或 participant。
- 通过 FD、DVARS、tSNR 等指标自动给出科学意义上的 pass/fail。
- 对 T1 defacing，或保证输出满足公开发布所需的完整匿名化。
- 调度到 Slurm 等集群系统；`execution.runner` 当前只支持 `local`。

## 2. 数据和采集协议要求

### 2.1 Subject 与 session

一个 batch 固定对应一个 BIDS subject。`plan-batch` 将 `--data-root` 下每个非隐藏一级
子目录视为一次采集；固定辅助目录 `Session_design/` 不参与 session 发现。

session 时间按以下优先级确定：

1. DICOM sidecar 的 `AcquisitionDateTime`。
2. acquisition、series 或 study date/time 的可用组合。
3. 目录名中最后一个 `YYYYMMDD_HHMMSS` 模式。

时间必须可解析且唯一。排序后依次标记为 `ses-01`、`ses-02` 等；手工重排
`batch.yaml` 会在加载时被拒绝。

### 2.2 T1 与场图

当前 batch 协议固定要求：

- `ses-01` 恰好包含一个 T1w series。
- `ses-02` 及以后不能包含 T1w series。
- 每个 session 都有 Siemens phasediff 场图所需的 `magnitude1`、`magnitude2` 和
  `phasediff`。
- `ses-01/run-01` 必须在 selected runs 中，用于创建共享 registration。

场图和 BOLD 属于各自 session；T1 及其结构像派生物由所有 session 共享。

### 2.3 BOLD 协议

发现层将 `SeriesDescription` 转为小写后，只把同时包含 `task` 且
`Modality: MR` 的 series 归类为 BOLD；生成的 dcm2bids 配置使用
`SeriesDescription: TASK*`。因此当前协议预期任务 series description 以大写
`TASK` 开头；不满足时可能出现“发现为 BOLD、转换规则未匹配”的差异，必须在
batch manifest 审核时修正。

规划器按 DICOM `SeriesNumber` 排序这些 BOLD series，并映射为 `run-01`、
`run-02` 等。source directory 先用规范化 description 匹配，再用 series number
消歧；DICOM file count 是该匹配目录中所有普通文件的数量，不按扩展名过滤，因此
series 目录不应混入说明文件或其他辅助文件。

DICOM/BIDS audit 遍历完整 `run_mapping`，包括 `selected: false` 的 BOLD；只有设计、
GLM 和后续分析输入限定为 selected runs。运行时要求 selected runs 的 BIDS metadata
包含并保持一致的：

- `RepetitionTime`
- `SliceTiming` 项数
- `EffectiveEchoSpacing`
- `PhaseEncodingDirection`

功能预处理的 `epi_reg` 当前只接受 `PhaseEncodingDirection: j` 或 `j-`。配置只支持
`dummy_scans: 0` 和 `distortion_correction: siemens_phasediff`。

两种 single-session GLM（`surface_first` 和 `volume_first`）共用输入检查，均要求
TR 为 1.5 秒。不同 TR 的数据不能直接使用任一 single-session 模式；预处理本身仍从
每个 BOLD JSON 读取实际 TR。generic cross-session 的 TR 规则见第 13.2 节。

## 3. 输入目录及命名约定

### 3.1 推荐布局

```text
<SUBJECT_SOURCE_DIR>/
├── <DICOM_SESSION_1>/
├── <DICOM_SESSION_2>/
├── ...
└── Session_design/
    ├── ses-01_design.npy
    ├── ses-02_design.npy
    └── ...
```

原始 DICOM 应保持只读。`--workdir` 必须与源数据分离，并预留 BIDS、中间 NIfTI、
surface、GLM、beta、日志和 QC 所需空间。

### 3.2 Session design 文件名

`plan-batch --design-root` 和 `attach-design` 会在 design root 下递归查找以下名称。
其中 `<SUBJECT>` 是规范化后的 `sub-XX`，`<SESSION>` 是 `ses-XX`：

```text
<SUBJECT>_<SESSION>.npy
<SUBJECT>_<SESSION>_design.npy
<SESSION>.npy
<SESSION>_design.npy
session_XX.npy
session_XX_design.npy
session-XX.npy
session-XX_design.npy
XX.npy
XX_design.npy
```

零个匹配表示设计缺失；同一 session 匹配多个文件会失败。推荐每个 session 只保留
一个清晰的 `<SESSION>_design.npy`。

### 3.3 Global design

统一 cross-session GLM 使用一个独立的 scalar object `.npy`。当前仓库只验证和消费
该文件，不负责从 session designs 自动生成它。格式见第 9、11 和 13 节。

## 4. 环境、依赖和版本记录

### 4.1 Python 安装

项目元数据要求 Python 3.9 或更高版本：

```bash
python -m pip install -e '.[glm]'
fmri-agent --help
```

开发环境可安装：

```bash
python -m pip install -e '.[glm,dev]'
```

核心 Python 依赖包括 NumPy、PyYAML、Nibabel、Matplotlib 和 Nilearn；`glm` extra
增加 GLMsingle 和 SciPy。

### 4.2 外部工具

运行完整流程需要 dcm2niix、dcm2bids、BIDS Validator、FSL 和 FreeSurfer。

代码明确要求 BIDS Validator 1.15.0：优先使用匹配的 `bids-validator`，否则通过
`npx --yes bids-validator@1.15.0` 执行。后者可能需要网络和 npm 环境。

代码不强制 dcm2niix、dcm2bids、FSL 或 FreeSurfer 的特定版本号。因此不能仅凭
本文档假定环境等价。每次正式处理应记录实际可执行文件、FSL version 文件、
FreeSurfer build stamp 和 Python package versions。

### 4.3 工具环境

规划时读取：

```text
FSLDIR            默认 /usr/local/fsl
FREESURFER_HOME   默认 /usr/local/freesurfer
SUBJECTS_DIR      默认 /usr/local/freesurfer/subjects
```

这些路径写入各 session 的 `pipeline.yaml`。运行时从 resolved config 重建
`FSLDIR`、`FREESURFER_HOME`、`SUBJECTS_DIR`、`FSLOUTPUTTYPE=NIFTI_GZ` 和 PATH
前缀；规划后修改 shell 环境不会静默覆盖已固化路径。

在普通 orchestrator 中，外部命令的解析路径、size、mtime，FSL/FreeSurfer version
文件，以及 GLMsingle、Nibabel、NumPy、SciPy 版本会进入相应 stage 的 toolchain
fingerprint。滚动预处理计划的覆盖范围见第 16.2 节。

## 5. 配置生成、审核与确认

### 5.1 Batch 规划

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

设计尚未完成时可省略 `--design-root`。`--runs 01 02 ...` 会把同一显式选择应用到
每个 session；省略时每个 session 使用发现到的全部 BOLD series。

规划生成：

```text
<SUBJECT_WORKDIR>/
├── batch.yaml
├── batch_manifest.tsv
└── ses-XX/
    ├── pipeline.yaml
    ├── dcm2bids_config.json
    ├── run_manifest.json
    └── dry_run.json
```

`batch.yaml` 包含 session 顺序、共享 anatomy 来源、每个 session 的配置路径和
`batch_execution` 资源策略。每个 session 仍有独立配置、状态库、日志和 QC 目录。

### 5.2 生成配置的主要默认值

新规划使用：

```yaml
anatomical:
  bet_fraction: 0.5
  wm_threshold: 0.5
  gm_threshold: 0.4
preprocessing:
  slice_timing: {mode: from_bids}
  dummy_scans: 0
  distortion_correction: siemens_phasediff
  output_voxel_size: [2.0, 2.0, 2.0]
  max_parallel_runs: 1
glm:
  mode: surface_first
  hemispheres: [lh, rh]
  fallback_model: typeb_if_typed_missing
  stimdur: 3.0
surface:
  space: fsaverage5
  smoothing_fwhm: 4.0
beta_extraction:
  remove_every_n: null
execution:
  runner: local
  max_cpus: 4
  max_memory_gb: 64
  overwrite: false
```

设计 pending 时生成器可能暂存 `stimuli_per_run: 105`，但设计相关参数仍是 blocking
状态，不能进入 GLM。这是兼容占位值，不是新实验的科学默认；关联设计或人工审核配置
后必须以实际设计为准。

`execution.max_memory_gb` 是 session 配置中的资源声明，不实施进程级内存隔离。
滚动队列使用另一组可执行的 admission limits，见第 8 节。

### 5.3 人工审核

确认前至少检查：subject 身份和 session 时间、唯一 T1、BOLD/run 映射、场图、TR、
slice timing、phase encoding、FreeSurfer 映射、design、trial 规则、输出路径和资源预算。

```bash
fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>
```

该命令只把 `needs_confirmation` 参数标为 confirmed，并记录 reviewer。`missing` 或
`conflict` 不会被放行。设计 pending 时仍可执行到功能预处理，但不能进入
`validate_design` 及后续阶段。

## 6. Batch、subject、session 和 run 的关系

### 6.1 公共 stage DAG

```text
discover
-> generate_config
-> validate_config
-> convert_bids
-> bids_validate
-> dicom_bids_audit
-> anat_fieldmap
-> freesurfer_prepare
-> preprocess_func
-> validate_design
-> project_func_surface
-> glmsingle
-> volume_to_surface
-> mask_betas
-> qc_report
```

`--stage` 表示执行到该终点，不表示只运行该 stage。普通 orchestrator 从依赖链起点
检查可复用性，只执行签名或产物不再有效的阶段。

### 6.2 Subject 级共享与 session 私有项

batch 内共享 `ses-01` T1 派生物、FreeSurfer reconstruction 和
`preproc/<subject>/reg_output/`。BIDS session、场图、功能 run、配置、状态库、GLM、
surface、masked beta、日志和 QC 属于各 session。滚动队列预检私有输出不能碰撞。

### 6.3 两种 batch 执行器

推荐的功能预处理入口是 `run-preprocess-sessions`：所有 session 的 runs 进入同一个
subject 级队列。`run-batch` 按 `batch.yaml` 顺序逐 session 运行公共 stage DAG，用于
兼容执行、surface 准备和其他按 stage 到终点的工作。

## 7. T1、场图和共享解剖产物

### 7.1 T1 处理

`ses-01` 依次执行 `bet2 -f 0.5`、`fast -B -I 10 -l 10`，将 PVE2 以 0.5 threshold
二值化为 WM，将 PVE1 以 0.4 threshold 二值化为 GM。主要产物位于：

```text
preproc/<subject>/ses-01/anat_fieldmap/
├── T1_brain.nii.gz
├── T1_brain_pve_*.nii.gz
├── T1_brain_restore.nii.gz
├── T1_brain_seg.nii.gz
├── T1_wmseg.nii.gz
└── T1_gm_mask.nii.gz
```

后续 session 的 `t1_selector.strategy` 为 `shared_session_preprocessed`，并显式记录
source session、T1 路径和 anatomy preproc 目录。

### 7.2 场图处理

每个 session 对 magnitude1 执行 `bet2 -f 0.5`，腐蚀 brain mask 一次，再执行
`fsl_prepare_fieldmap SIEMENS`。delta TE 来自双回波 metadata。输出为
`fmap_mag_brain1.nii.gz`、`fmap_mag_brain.nii.gz` 和 `fmap_rads.nii.gz`。

### 7.3 FreeSurfer

新规划默认 `freesurfer.mode: existing`，要求映射 subject 存在 `mri/brainmask.mgz`、
`surf/lh.white` 和 `surf/rh.white`。`recon_all` 模式执行
`recon-all -s <name> -i <T1> -all`，必须在确认前审核资源和 subject 名称。

## 8. 功能预处理阶段及资源要求

### 8.1 推荐命令

```bash
fmri-agent run-preprocess-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions all
```

`--sessions` 也接受 `01,02,03`。如果只请求 later sessions，计划自动加入 dependency-only
`ses-01`，并只处理其 `run-01` 以生成共享 registration。

`--skip-prepare` 不生成 conversion、anatomy、FreeSurfer 或场图，而是要求这些产物
已存在并通过恢复检查。`--force` 只接受到 `freesurfer_prepare` 为止的准备
stage；已有冻结 `batch_preprocess_plan.json` 时不允许再 force 任何准备 stage。

### 8.2 准备与 run phase

队列按依赖准备 DICOM/BIDS、BIDS validation、DICOM/BIDS audit、共享 anatomy、每
session 场图和 FreeSurfer。准备完成的 session 可以立即释放 runs，不等待全部 session。

每个 run 拆为三个可恢复 phase：

```text
epi_ready:  slicetimer -> mcflirt -> epi_reg
applywarp:  applywarp --interp=spline
downsample: mri_convert --voxsize 2 2 2
```

TR、slice timing、echo spacing 和 phase encoding 来自对应 BOLD sidecar。默认将
`SliceTiming / TR` 写入 `slice_timing_fraction.txt`；规划时的 `--slice-timing-file`
可指定已审核的 `[0,1)` fractional timing。预处理保留全部 volumes；`drop_last_trs`
只在设计验证和 GLM 输入应用。

### 8.3 Registration-ready 依赖

`ses-01/run-01` 在 `epi_ready` 后生成 native one-volume registration，在 `downsample`
后生成 downsampled 4D registration：

```text
reg_output/register.dof6.dat
reg_output/init.register.dof6.dat
reg_output/register.dof6.dat.mincost
reg_output/register.dof6.dat.param
reg_output/register.downsampledfunc.dof6.dat
reg_output/init.register.downsampledfunc.dof6.dat
reg_output/register.downsampledfunc.dof6.dat.mincost
reg_output/register.downsampledfunc.dof6.dat.param
```

later-session volume preprocessing 不依赖 registration，可与其并行；
`project_func_surface` 及后续 surface 工作必须等待 registration 完整。

### 8.4 调度和资源默认值

队列按 chronological session round-robin，各 session 内 run 升序；critical 的
`ses-01/run-01` 优先，slot 空闲后立即补充任务。

```yaml
max_session_prepare_workers: 2
max_run_workers: 10
max_heavy_workers: 10
max_io_workers: 6
applywarp_memory_gb: 48.0
mri_convert_memory_gb: 8.0
memory_budget_gb: 600.0
memory_reserve_gb: 300.0
glm_session_workers: 2
resource_sample_interval_seconds: 5.0
max_attempts: 1
```

`max_run_workers` 受 CPU affinity 限制。有效内存预算为配置预算与
`effective available memory - reserve` 的较小值，并考虑 cgroup。applywarp 按 48 GiB、
downsample 按 8 GiB 做 admission。这些限制控制并发，不是操作系统硬内存隔离。

按默认值，至少需要约 `300 + 48 = 348 GiB` effective available memory 才能接纳一个
applywarp；低于该值会在调度前失败。较小的专用机器必须按实际可用内存显式降低
reserve/budget，并保证有效预算仍不小于单任务 reservation，例如：

```bash
fmri-agent run-preprocess-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions all \
  --memory-budget-gb 120 \
  --memory-reserve-gb 32 \
  --applywarp-memory-gb 48 \
  --max-heavy-workers 1
```

CLI 可覆盖 run/heavy/I/O worker、memory budget/reserve 和 applywarp memory；策略进入
冻结计划。应按机器和其他负载审核，而不是机械使用 10。同一 subject workdir 的
整个规划和执行期由 `.batch_preprocess.lock` 互斥，不能同时启动两个滚动预处理协调器。

### 8.5 失败策略

默认不 fail-fast：普通 run 失败不阻止独立 session/run，依赖 phase 会 blocked。
registration 失败不阻止 later-session volume 输出，但整体报告无效且 surface 不能继续。
`--fail-fast` 会在失败后启动取消。

## 9. 设计矩阵格式、run 映射和 TR 校验

### 9.1 Session design

接受 `(runs,timepoints,conditions)`、`(1,runs,timepoints,conditions)`，以及包含 `design`
的 scalar object `.npy`。object 可以包含 `condition_ids`。值必须有限、为 0/1，每个 TR
至多一个 active condition。

### 9.2 规划和关联限制

`plan-batch --design-root` 与 `attach-design` 自动检查要求：

- run 轴覆盖 DICOM 发现的全部 BOLD series，而不只是 selected runs。
- 每个 run 至少一个 event，且所有 run event 数一致。
- DICOM volume count 可推导，并共同给出一个非负 `drop_last_trs`。

因此当前自动规划不会从事件数不同的 design 自动生成逐 run 列表；它会报告
`design runs have inconsistent event counts`。执行层的 variable-count 支持见第 10 节。

### 9.3 Run、时间点和 TR

`selected_run_indices` 固定为 BIDS run number 减 1，例如 `run-03 -> 2`。每个 selected
run 必须满足：

```text
functional volumes - drop_last_trs == design rows
```

`drop_last_trs` 是一个 session 整数，必须对全部 selected runs 成立。GLM 输入还要求
空间 shape、affine 和 TR 一致；`surface_first` 与 `volume_first` 均要求 TR 约等于
1.5 秒。

### 9.4 events.tsv

BIDS events 使用 `onset = design row * TR`、`duration = glm.stimdur`，trial type 写为
`condition-0001` 等。当前不会把 payload `condition_ids` 写入 `events.tsv`。

## 10. 动态或固定 trial 数量的当前行为

`beta_extraction.stimuli_per_run` 接受：

```yaml
stimuli_per_run: 63
stimuli_per_run: [63, 62, 63]
stimuli_per_run: from_design
```

整数应用于每个 selected run；列表必须与 runs 一一对应且均为正整数；`from_design`
在执行时逐 run 计数。自动规划/关联目前只推导统一整数。手工审核后的列表和
`from_design` 可由设计验证、`--auto-runs` 和 `mask_betas` 执行。configured counts、
设计真实 counts 和 GLM beta trial 维必须一致。

`remove_every_n: null` 保留全部 trial。正整数 N 会在每个 run 内分别去掉第
N、2N、3N 个 trial，不跨 run 连续计数。过滤影响 beta 列、condition IDs 和 offset。

## 11. condition_ids、metadata 和 stimulus offset 契约

### 11.1 Session design IDs

payload `condition_ids` shape 必须等于 condition 轴，字符串不能为空且唯一。
`validate_design` 在写 events 和启动 GLM 前完成该检查，并在
`design_validation.json` 记录是否提供及其数量。trial 顺序按 run、再按 onset TR；
过滤后的 `sessionXX_condition_ids.npy` 与 beta 列严格对齐。

### 11.2 独立 session offset

`run-glm-sessions` 预检到最大请求 session 的完整 batch 前缀。未请求的前序 session
不拟合 GLM，但其过滤后 trial 数计入 offset。metadata 使用 inclusive
`start_stim_idx`/`end_stim_idx`，使同一 session 单独或批量请求时索引一致。

### 11.3 Global design

cross-session global design 必须是 scalar object dict，包含：

```text
design
condition_ids
session_indicator
xvalscheme
run_metadata
trial_metadata
tr
stimdur
```

可选 `excluded_trial_metadata`。`design` 必须是有限二进制三维数组；`condition_ids`
唯一；`session_indicator` shape 为 `(1,runs)`，1-based、连续且按时间成块；
`xvalscheme` 每 session 一个 fold，精确等于该 session run indices。

`run_metadata` 必须覆盖连续的 zero-based design run index，每行至少包含
`design_run_index_zero_based`、`session_index`、`acquired_run_in_session`。

`trial_metadata` 每行必须包含：

```text
design_run_index_zero_based
chronological_trial_in_run
condition_column
condition_id
```

各行必须与设计的 run/condition 顺序一致；可选 `onset_tr`，提供时也会校验。
generic `excluded_trial_metadata` 每行至少需要有效 `condition_id`；actual-onsets
profile 还需要可解析的 `acquired_session` 和正整数 `acquired_run_in_session`。

### 11.4 Cross-session profiles

- `generic` 不固定 shape、trial 或 repetition 数，只实施通用结构和输入检查。
- `sub04-20260723` 固定 `(81,224,1701)`、5103 trials、9 sessions、每 run 63 events、
  run counts `[9,12,10,9,9,9,8,6,9]`、每 condition 三次且跨三 session、TR/stimdur
  1.5/3.0。
- `sub04-20260723-actual-onsets` 固定相同 shape/run counts 和 5101 trials；zero-based
  global run 30、58 为 62 events，其余 63；1699 conditions 三次、2 conditions 两次，
  前者各跨三个 session、后者各跨两个 session；TR/stimdur 为 1.5/3.0。两条 excluded
  metadata 的 condition ID 集合必须等于两个两次重复 conditions，session/run 集合必须
  等于两个短 runs；当前不核对特定 condition-run 配对或 excluded onset。

固定 profile 还要求每个半球 10242 个 surface vertices，且 LH/RH mask 合计选中
2374 个 vertices。它们只能用于对应已审核实验，不能作为其他 subject 的默认规则。

## 12. Surface 投影和空间约定

默认 `surface_first` 先把 `f_downsampled.nii.gz` 以 downsampled registration、trilinear、
projection fraction 0.5、cortex only 投影到 LH/RH native surface，再转到未平滑的
`fsaverage5`。GLM 输入前不平滑；single-trial beta 拟合后才做 4 mm FWHM smoothing。

```text
surface/functional/<subject>/<session>/run-XX/
├── lh.func.nativesurface.nii.gz
├── rh.func.nativesurface.nii.gz
├── lh.func.fs5.nii.gz
└── rh.func.fs5.nii.gz
```

投影后检查四维 shape 和时间点。LH 后 RH 是模型、拼接和 mask 的固定顺序。

## 13. GLMsingle 输入、双半球模型及 fallback

### 13.1 独立 session 模型

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-XX \
  --sessions 01,02,03
```

每个请求 session 拟合一个独立模型，从 `validate_design` 运行到 `qc_report`，并严格
核对 frozen batch 的已预处理 runs。请求 session 默认最多并行 2 个，可用
`--max-parallel-sessions` 覆盖；session 内固定先 LH 后 RH。

计划写 `batch_glm_sessions_plan.json`，报告写 `batch_glm_sessions.json`。输入 surface
BOLD 以 float64 送入 GLMsingle，GLM 前不平滑。三项 Type-D options 必须为 true。

每侧恢复优先 Type-D；缺失时可记录 Type-B。最终导出选择双半球共同模型：两侧都有
Type-D 则都用 Type-D；任一侧缺 Type-D 时两侧必须都有 Type-B，否则失败。

### 13.2 统一 cross-session 模型

cross-session 命令只消费已有 `lh/rh.func.fs5.nii.gz`，不会生成 surface BOLD。先执行：

```bash
fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions 01,02,03 \
  --from-stage validate_design \
  --stage project_func_surface
```

再执行：

```bash
fmri-agent run-glm-cross-session \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-XX \
  --sessions 01,02,03 \
  --global-design <GLOBAL_DESIGN.npy>
```

至少两个 session；所有 session 科学设置必须一致并使用 `surface_first`、LH/RH 顺序和
完整 Type-D options。global design run metadata 必须与 frozen batch session/run 逐项
相同。

`generic` profile 只校验 global-design payload 内的 `tr` 和 `stimdur` 为有限正数，当前
不会再与 BOLD sidecar 中的 TR 自动交叉核对；这项一致性必须在 global design 审核时
人工确认。两个固定 sub04 profile 才强制 1.5/3.0 秒。

该模式对所有 selected runs 拟合一个模型，使用 leave-one-session-out，先 LH 后 RH。
默认 `profile=generic`、`chunklen=2500`、`seed=0`，输出到
`<workdir>/glm_cross_session/<subject>`；自定义 output root 必须在 batch workdir 内。

cross-session 只接受 Type-D，无 Type-B fallback。surface/mask 输入先检查 finite、
geometry 并计算 SHA-256。计划为 `batch_glm_cross_session_plan.json`，报告为
`batch_glm_cross_session.json`。schema 3 `analysis_manifest.json` 位于输出根内；
lock 是输出根的同级隐藏文件 `<parent>/.<output-name>.cross-session.lock`，不在输出根内。

## 14. Beta 平滑、拼接、过滤和 mask

### 14.1 独立 session

surface-first 原始和平滑 beta 位于 `surface/full/<subject>/`，文件为
`{hemi}.betas_sessionXX.fs5.nii.gz` 和 `{hemi}.betas_sessionXX.fs5_sm.nii.gz`。

`mask_betas` 先按 LH/RH 拼接 vertices，再逐 run 过滤 trial columns，随后以同一半球
顺序拼接 `{hemi}.nsdgeneral.mgz` mask。最终 shape 为：

```text
(N_mask_vertices, N_retained_trials)
```

```text
masked_betas/full/<subject>/fsaverage5/
├── sessionXX_betas.npy
├── sessionXX_metadata.npy
└── sessionXX_condition_ids.npy   # payload 提供 condition_ids 时
```

metadata 包含 session、trial 数、inclusive start/end index、shape 和 vertex 数。

### 14.2 Cross-session

`<cross-output>/masked_betas/full/<subject>/fsaverage5/` 包含：

```text
global_betas.npy
sessionXX_betas.npy
sessionXX_metadata.npy
condition_mean_betas.npy
condition_ids.npy
condition_trial_indices.npy
condition_repetitions.npy
trial_metadata.npy
excluded_trial_metadata.npy
run_metadata.npy
session_offsets.json
```

global/session betas 为 float64。`condition_trial_indices.npy` 用 `-1` 填充不同 repetition
的空位，condition mean 忽略负数 padding。已有输出必须与本次计算逐值一致，否则失败。

## 15. QC 生成、程序化检查和人工目视检查

主要 QC 包括 `bids_validation.json`、`dicom_bids_audit.json`、
`preprocess_func_execution.json`、`design_validation.json`、
`functional_surface_projection.json`、`glm_input_validation.json`、
`glm_execution*.json`、`surface_validation.json`、`preprocessing_visual_qc.json`、
`qc_summary.json` 和自包含 `qc_report.html`。

`run-preprocess-sessions` 停在 `preprocess_func`，不自动生成 HTML。可从现有输出重建：

```bash
fmri-agent build-qc-report \
  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
```

`--runs 01 02` 可限制 runs。该命令覆盖 QC 报告，但不运行 stage 或更新 state。

报告尽可能覆盖 T1、组织 mask、FreeSurfer ribbon、场图、slice timing、motion/Power
FD、voxel shift、BOLD-to-T1、重采样、DVARS、global signal、carpet、tSNR 和 surface
tSNR。缺失 reportlet 输入产生 warning，不是自动科学失败。

Power FD 使用 MCFLIRT 前三列旋转、后三列平移和 50 mm 头半径。0.5 mm 只是视觉
参考线，DVARS 保留 BOLD intensity units。

`qc_summary.valid` 只表示纳入的 execution tasks 都 completed。代码固定写
`visual_review_required: true` 和 `automatic_scientific_pass: null`。reviewer 仍必须目视
检查；当前没有人工 QC hard gate 或自动数据排除。

## 16. 状态记录、fingerprint、恢复和定向重跑

### 16.1 普通 stage

每个 session 的 `state.sqlite` 保存状态、stage signature、输出和 stat。signature 组合
implementation、上游 chain、相关配置、外部输入和 toolchain。普通输出复用检查
`path + size + mtime_ns`；部分外部输入使用 SHA-256，不能宣称所有输出逐内容哈希。

```bash
fmri-agent status --config <pipeline.yaml> [--run-id <RUN_ID>]
fmri-agent resume \
  --config <pipeline.yaml> \
  --stage <TARGET_STAGE> \
  [--run-id <RUN_ID>]
```

`run` 只处理一个 `pipeline.yaml`；`run-batch` 从已确认的 `batch.yaml` 选择 session，
再为每个 session 调用同一个普通 orchestrator。`run-batch --sessions all` 是默认值；
逗号列表会去重并按 batch 时间顺序执行，不会自动补入依赖 session。

`--stage` 是包含依赖链的终点；`--from-stage` 是包含在执行链中的起点，不是“之后”。
未指定起点时从 `discover` 开始。`--force <stage>` 重建该 stage，并级联重建本次执行链
后续 stages；force stage 必须位于 `--from-stage` 到 `--stage` 的闭区间内，只应用于
定位清楚的修复。

`run-batch` 将报告写入 `batch_run_<stage>.json`。除目标 stage、force stage 和逐 session
结果外，报告还记录规范化并按 batch 排序的 `requested_sessions`，以及实际请求的
`start_stage`；未指定 `--from-stage` 时后者为 `null`。

### 16.2 滚动预处理

首次运行写 schema 2 `batch_preprocess_plan.json`，包含 input、task DAG、输出所有权、
资源策略、实现和 toolchain identity。计划的 `toolchain_fingerprints` 对每个 included
session 分别记录 `convert_bids`、`bids_validate`、`anat_fieldmap`、
`freesurfer_prepare` 和 `preprocess_func`，覆盖滚动执行器实际使用的转换、验证、FSL、
FreeSurfer 和功能预处理工具。旧的单值 `toolchain_fingerprint` 继续保留为
`ses-01/preprocess_func` 兼容摘要。已有计划与当前输入/策略不同时，在新处理前拒绝；
已有计划也拒绝 `--force` preparation stage。

状态位于各 session state；活动和回执位于 `logs/batch_task_runtime/activity/` 与
`receipts/`。回执核对 path/size/mtime，并结合 phase 语义检查 NIfTI、finite、volume、
motion 和 timing。损坏输出标 stale、重命名为 `.invalid-*` 后重建。

同 host 的匹配 orphan command 会被等待和接管；另一 host 的 live activity 被拒绝。
interrupted、stale、blocked tasks 重启后回到 pending。failed task 只在
`--retry-failed` 且 attempt 小于 `max_attempts` 时重试；默认 1 不提供额外重试机会。

### 16.3 GLM 计划和 manifest

两种 batch GLM 使用 versioned plan：分析选择变化时只按旧 `plan_id` 归档计划文件，
再写新计划；这不会自动归档 cross-session output root。cross-session manifest 记录
global design、surface/mask、参数、双半球模型和 exports。若既有
`analysis_manifest.json` identity 与新实验不同，命令直接失败，必须改用新的
`--output-root`，或在人工归档旧输出后重试。

只有 manifest identity 匹配时才进入恢复；此时 Type-D、DESIGNINFO 或输出 SHA-256
不匹配的结果文件会重命名为 `.invalid-*` 后重建。

## 17. 输出目录、文件语义和归档要求

```text
<SUBJECT_WORKDIR>/
├── batch.yaml
├── batch_manifest.tsv
├── batch_preprocess_plan.json
├── batch_preprocess_report.json
├── batch_run_preprocess_func.json
├── batch_glm_sessions_plan.json
├── batch_glm_sessions.json
├── batch_glm_cross_session_plan.json
├── batch_glm_cross_session.json
├── glm_cross_session/<subject>/
├── logs/batch_preprocess_telemetry.jsonl
├── preproc/<subject>/
│   ├── reg_output/
│   └── ses-XX/run-XX/
└── ses-XX/
    ├── pipeline.yaml
    ├── state.sqlite
    ├── bids/
    ├── glm/
    ├── surface/
    ├── masked_betas/
    ├── logs/
    └── qc/
```

文件只在相应模式运行后生成。为可追溯性，建议归档确认后的 configs、manifest、计划、
resolved configs、命令日志、状态、QC、最终 beta/metadata 和实际软件环境。长期保存
服从机构数据政策。

workdir、DICOM、BIDS/NIfTI、design、状态和日志可能含受限数据或路径，不得纳入 Git。
finalization 清除已知 sidecar 敏感字段和 `tmp_dcm2bids`，但不 deface T1，也不构成
公开发布级匿名化。

## 18. 单 session、延后设计及兼容模式

### 18.1 延后设计

无设计时省略 `--design-root`。预处理后执行：

```bash
fmri-agent attach-design \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --design-root <DESIGN_ROOT>
```

命令逐 session 更新配置和 manifest；BIDS 已存在时写 events。缺失和冲突使命令非零，
但已成功关联的 session 保留。随后让正式 BIDS QC 覆盖 events：

```bash
fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions all \
  --from-stage bids_validate \
  --stage bids_validate \
  --force bids_validate
```

设计只属于 `validate_design` 及后续普通 stage signature。但冻结 preprocess plan 也包含
config identity；后补设计可能使已有计划不再匹配，因此设计时点应在正式运行前确定。

### 18.2 Standalone 单 session

```bash
fmri-agent plan \
  --data <RAW_DICOM_DIR> \
  --workdir <SESSION_WORKDIR> \
  --subject sub-XX \
  --session ses-01 \
  --design <DESIGN.npy> \
  --runs 01 02 \
  --freesurfer-subject <FREESURFER_SUBJECT>
fmri-agent validate --config <SESSION_WORKDIR>/pipeline.yaml --stage qc_report
fmri-agent run --config <SESSION_WORKDIR>/pipeline.yaml \
  --stage qc_report --run-id sub-XX-ses-01
```

只到 `preprocess_func` 可省略 design。standalone later session 必须显式配置共享 T1 和
registration。需要 batch 全局 offset 时应使用 `run-glm-sessions`。

### 18.3 兼容模式

`glm.mode: volume_first` 先在 volume 拟合一次 GLMsingle，再将 beta 投影和平滑到
surface。beta volume affine 取第一个 selected run，但 legacy surface-mask 生成固定使用
该 session 的 `run-01/f_skip_stc_mc_fm_1vol.nii.gz`，因此需要存在该 run-01 产物。
新规划默认 `surface_first`，两种模式不应无审核混用。

`run-batch --stage <stage>` 是逐 session 的兼容/通用入口；可用 `--sessions` 限定
session，并用 `--from-stage` 截断前置 stage。`preprocess-existing` 只在已有 BIDS
validation 和 DICOM/BIDS audit 均 valid 时运行配置中的预处理。历史结果
比较使用 `verify-reference --config ... --reference-preproc-root ...`，只有 reference
来源和协议可信时才有解释意义。

## 19. 新被试执行检查清单

1. 保持 DICOM 只读，将同一 subject 的所有 session 放在共同父目录。
2. 确认最早 session 唯一 T1、每 session 场图和全部 BOLD series。
3. 审核 session designs；统一 GLM 还需独立审核 global design。
4. 运行一次 `plan-batch`，检查 manifest 和各 `pipeline.yaml`。
5. 核对身份、session/run、TR、slice timing、FreeSurfer、输出和资源。
6. 运行 `confirm-batch`，再用 `run-preprocess-sessions --sessions all`。
7. 检查 preprocess plan/report/telemetry，并对每个 session 生成人工 QC。
8. 后补设计时 attach，并 force BIDS validation 覆盖 events。
9. 选择独立 session 或统一 cross-session GLM，并记录分析范围。
10. 检查 GLM、surface、beta shape、trial/condition metadata 和 offset。
11. 归档配置、计划、环境、日志、状态、QC 和结果，不提交受限数据。

## 20. 已知限制

- T1 固定只在 `ses-01`，registration driver 固定 `ses-01/run-01`。
- 自动关联要求 session design 的 run event 数一致，不能自动生成逐 run count 列表。
- `events.tsv` 使用 `condition-NNNN`，不写 payload `condition_ids`。
- 两种 single-session GLM 均固定 TR 1.5、stimdur 3.0、fsaverage5、4 mm、LH/RH 和
  Type-D options。
- `generic` cross-session GLM 不自动将 payload TR 与 BOLD sidecar 交叉核对。
- actual-onsets profile 只分别核对 excluded condition 集合和 session/run 集合，不核对
  逐行 condition-run 配对或 excluded onset。
- 预处理只实现 Siemens phasediff、dummy scans 0 和 `j`/`j-` phase encoding。
- global design 必须由仓库外生成并审核。
- cross-session GLM 只接受 Type-D，无 Type-B fallback。
- 自动 QC 不设科学 hard gate，也没有 reviewer pass/fail 数据模型。
- 普通 stage 输出复用不是全内容 SHA-256。
- 预处理冻结计划不能原地加入 sessions 或修改策略。
- 当前只支持 local execution；resource admission 不是容器或调度器硬限制。
