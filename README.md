# fMRI Toolkit

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)
[![Tested with FreeSurfer 6.0.0](https://img.shields.io/badge/tested-FreeSurfer%206.0.0-green.svg)](https://surfer.nmr.mgh.harvard.edu/)
[![Tested with FSL 6.0.5](https://img.shields.io/badge/tested-FSL%206.0.5-orange.svg)](https://fsl.fmrib.ox.ac.uk/fsl/)

面向多 session 视觉任务 fMRI 的配置驱动自动化流水线。它从 DICOM 开始，完成
BIDS 转换与审计、功能预处理、surface 投影、左右半球 GLMsingle、beta 平滑与拼接，
最终输出 fsaverage5 空间中的 masked single-trial beta 和 trial metadata。

> [!IMPORTANT]
> 当前版本为 `0.1.0` 研究软件。流程执行成功只表示计算阶段和程序化验证通过，
> 不能替代对 BIDS、配准、设计矩阵、脑表面数据和 beta 结果的科学质量审核。

## 导航

- [工作流概览](#工作流概览)
- [核心优势](#核心优势)
- [适用范围与协议约束](#适用范围与协议约束)
- [标准处理协议](STANDARD_PROCESSING_PROTOCOL.md)
- [安装](#安装)
- [运行前准备](#运行前准备)
- [快速开始](#快速开始)
- [配置与执行](#配置与执行)
- [输出与 QC](#输出与-qc)
- [状态与恢复](#状态与恢复)
- [高级用法](#高级用法)
- [数据安全](#数据安全)
- [开发与贡献](#开发与贡献)
- [许可证](#许可证)

## 工作流概览

默认工作流使用 `glm.mode: surface_first`：

```text
DICOM → 数据发现与配置 → BIDS 转换、验证与审计 → T1 与场图预处理 → FreeSurfer
      → 功能预处理 → 设计矩阵、run 与 TR 校验 → BOLD 投影至 LH/RH native surface
      → 转换至未平滑 fsaverage5 → LH/RH GLMsingle → single-trial beta 4 mm 平滑
      → LH/RH 拼接 → nsdgeneral mask → masked beta、metadata 与 QC 汇总
```

同一被试的 session 按采集时间排序并依次运行。每个 session 使用独立配置、状态库、
日志和 QC；`ses-01` 提供共享 T1、FreeSurfer anatomy 和 bbregister 结果。
`qc_report` 是 `mask_betas` 之后的最后一个 stage；只有执行该 stage 才会生成汇总
JSON 和 HTML。`run-glm-sessions` 默认直接运行到该 stage，不需要再为每个 session
手工执行一次 `resume`。

## 核心优势

- **配置驱动**：输入选择、科学参数、资源配置和输出位置集中保存在
  `pipeline.yaml`，便于审核、归档和复用。
- **端到端自动化**：统一管理 DICOM 发现、BIDS、预处理、surface GLM 和 masked
  beta 导出，减少跨脚本传递路径和参数的人工操作。
- **多 session 编排**：自动确定 session 顺序，复用 subject 级 anatomy 与
  registration，并保持每个 session 的运行状态相互独立。
- **分阶段质量控制**：在 BIDS、功能预处理、设计矩阵、surface 输入、GLM 和 beta
  输出处设置验证门，输入冲突会在下游计算前终止。
- **可靠断点恢复**：SQLite 状态、输入输出指纹和结构化命令日志共同决定阶段能否
  复用；未变化的已完成阶段会自动跳过。
- **可控并行**：功能 run 通过 `max_parallel_runs` 有界并行，并要求不超过
  `max_cpus`；`max_memory_gb` 记录资源预算，但不实施运行时内存隔离。
- **可审计结果**：配置快照、外部命令、退出码、耗时、stdout、stderr 和 QC 报告
  都保存在 session 工作目录中。

## 适用范围与协议约束

当前自动化流程面向满足以下协议的数据。规划前应确认数据与这些约束一致：

| 项目 | 要求 |
|---|---|
| Batch 范围 | 一个 batch 对应一个 subject，可包含一个或多个 session |
| Session 排序 | 根据 DICOM acquisition time 排序并分配 `ses-01...ses-NN` |
| T1 | 仅 `ses-01` 包含并处理 T1；其他 session 共享 `ses-01` 解剖产物 |
| Registration | subject 级 bbregister 仅由 `ses-01/run-01` 创建并由后续 session 复用 |
| 场图 | 每个 session 使用自己的 Siemens phasediff 场图 |
| BOLD TR | 所有 selected runs 必须具有一致的 `RepetitionTime`，当前协议要求 1.5 秒 |
| 设计矩阵 | 预处理不要求；进入 `validate_design` 或后续 GLM stages 前必须提供。支持 `(runs, time, conditions)` 或 `(1, runs, time, conditions)` |
| 设计编码 | 必须为有限的 0/1 数值；每个 TR 至多一个 active condition |
| 事件数 | 不固定为某个全局值；由设计矩阵推导。当前规划与关联设计的检查要求同一 session 的全部设计 runs 一致 |
| 刺激时长 | `glm.stimdur` 固定为 3.0 秒 |
| Surface 空间 | `fsaverage5`，左右半球分别拟合 |
| 平滑 | GLM 使用未平滑 BOLD；single-trial beta 在拟合后进行 4 mm FWHM 平滑 |
| Trial 过滤 | 默认保留全部 trial；只有范式明确要求时才配置周期性过滤 |

如果扫描协议、TR、刺激时长、surface 空间或场图类型不同，不应直接套用当前配置。
应先扩展实现和验证规则，再对新协议进行独立验收。

规划、审核和预处理的完整实施要求见
[fMRI 标准处理协议](STANDARD_PROCESSING_PROTOCOL.md)。

当前 `plan-batch --design-root` 和 `attach-design` 要求设计矩阵的 run 轴覆盖该 session
中发现的全部 BOLD series，即使后续 GLM 只选择其中一部分。配置中的
`glm.design.selected_run_indices` 决定实际进入 GLM 的 runs。

## 安装

### Python 包

建议在独立环境中安装：

```bash
conda activate fmri
python -m pip install -e '.[glm]'
fmri-agent --help
```

开发环境：

```bash
python -m pip install -e '.[glm,dev]'
```

`fmri-agent` 等价于 `python -m fmri_pipeline.cli`。

### 外部工具

以下工具不会由 pip 安装，运行前必须可以从当前环境调用：

| 工具 | 要求或已验证版本 | 用途 |
|---|---|---|
| Python | `>=3.9` | CLI、配置验证和 Python stages |
| dcm2niix / dcm2bids | 可执行文件在 `PATH` | DICOM 发现与 BIDS 转换 |
| BIDS Validator | `1.15.0` | BIDS 数据集验证 |
| FSL | 已验证 `6.0.5` | BET、FAST、场图、运动和畸变校正 |
| FreeSurfer | 已验证 `6.0.0` | recon-all、bbregister、surface 投影与平滑 |
| GLMsingle | 由 `glm` extra 安装 | single-trial beta 估计 |

`plan` 和 `plan-batch` 在规划时读取 `FSLDIR`、`FREESURFER_HOME` 和
`SUBJECTS_DIR`；未设置时分别使用 `/usr/local/fsl`、`/usr/local/freesurfer` 和
`/usr/local/freesurfer/subjects`。这些值会写入 session 配置，后续运行从 resolved
config 重建工具环境和 PATH 前缀，不会被 shell 中后来修改的同名变量覆盖。
`conversion.command` 默认是可由 PATH 解析的 `dcm2bids`。自定义安装应在规划前设置
上述环境变量，或在确认 batch 前审核并修改 `execution.fsl_dir`、
`execution.freesurfer_home` 和 `freesurfer.subjects_dir`。

## 运行前准备

### 按阶段准备的信息

规划和预处理一个新 subject 时需要准备：

| 信息 | 说明 |
|---|---|
| DICOM session 根目录 | 每个一级子目录必须对应一次扫描 session；不要混入设计文件或其他辅助目录 |
| BIDS subject | 例如 `sub-05` |
| Subject 工作目录 | 保存 batch、session 配置、BIDS、预处理、GLM、surface、masked beta、日志与 QC |
| FreeSurfer subject | 默认使用 `$SUBJECTS_DIR` 中已有的重建，例如 `sub05` |
| Session 设计矩阵 | 预处理前可以不提供；进入 `validate_design` 及后续 GLM stages 前，每个 session 必须提供一个 `.npy` 文件 |
| Run 选择 | 确认需要排除的练习、localizer、中断或质量不合格 run |
| Slice timing 来源 | 默认读取逐 run BIDS metadata；也可以提供研究协议指定的固定文件 |
| Trial 选择规则 | 默认不删除 trial；需要过滤时显式配置 |
| Reviewer 标识 | 写入 batch 审核记录 |

未提供 `--design-root` 时，`plan-batch` 会将设计标记为 pending，配置仍可运行到
`preprocess_func`。在执行 `validate_design`、surface 投影、GLMsingle 或 beta 导出前，
必须使用 `attach-design` 关联并通过设计矩阵检查。

生成的配置默认使用已有 FreeSurfer reconstruction，即
`freesurfer.mode: existing`。如果需要运行 `recon_all`，必须在确认 batch 前显式修改
配置并检查 T1 输入、`subjects_dir`、计算资源和目标 subject 名称。

### 自动推导的信息

metadata 完整时，扫描和预处理参数由流程推导或验证；提供设计矩阵后，设计与 trial
参数也会自动推导或验证：

- session 时间顺序和 BIDS session label
- BOLD series 到 `run-XX` 的映射
- TR、slice timing、phase encoding 和 `EffectiveEchoSpacing`
- 场图 `delta TE`
- BOLD volume 数与设计矩阵时间点之差 `glm.drop_last_trs`
- 每个 run 的事件数 `beta_extraction.stimuli_per_run`
- 设计矩阵 run 轴到 selected runs 的映射

缺失、歧义或冲突不会被静默忽略，配置确认或对应验证阶段会失败。

### 设计文件命名

`--design-root` 会递归查找以下形式，其中 `XX` 是两位 session 编号：

```text
<subject>_<session>.npy
<subject>_<session>_design.npy
<session>.npy
<session>_design.npy
session-XX.npy
session-XX_design.npy
session_XX.npy
session_XX_design.npy
XX.npy
XX_design.npy
```

例如 `sub-05_ses-04_design.npy`、`session-04_design.npy` 和
`04_design.npy` 都可以匹配 `sub-05/ses-04`。同一 session 匹配到多个文件时会报告
歧义，必须先保留唯一候选。

## 快速开始

以下示例展示设计矩阵已经准备好时的推荐 multi-session 端到端路径。尖括号内容需要
替换为实际值；需要先预处理、后关联设计时参见“延后关联设计矩阵”。

### 1. 生成 batch 和 session 配置

```bash
fmri-agent plan-batch \
  --data-root <SUBJECT_DICOM_SESSIONS> \
  --design-root <DESIGN_ROOT> \
  --workdir <SUBJECT_WORKDIR> \
  --subject sub-05 \
  --dataset-id visual-study \
  --author "Visual Lab" \
  --freesurfer-subject sub05 \
  --anatomy-session ses-01
```

该命令只进行数据发现、参数推导和配置生成，不执行影像处理。主要规划产物为：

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

### 2. 审核并确认

检查 `batch_manifest.tsv` 和各 session 的 `pipeline.yaml`，重点确认：

- session 顺序和 DICOM 来源目录
- BOLD series 与 `run-XX` 的映射
- 中断或不应处理的 run 是否已排除
- T1 是否只来自 `ses-01`
- 设计文件、run 数、时间点和事件数
- slice timing 模式、trial 过滤规则和 FreeSurfer subject

确认无误后写入审核记录：

```bash
fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>
```

未确认的 batch 不能运行。

### 3. 执行到功能预处理 QC 门

```bash
fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage preprocess_func
```

该命令会从首个阶段开始，依次完成 BIDS 转换与验证、DICOM/BIDS 审计、T1 和场图
处理、FreeSurfer 准备以及功能预处理。完成后应检查：

- `bids_validation.json`
- `dicom_bids_audit.json`
- `preprocess_func_execution.json`

已有预处理输出时，可在不重跑预处理或 GLM 的情况下生成视觉报告：

```bash
fmri-agent build-qc-report \
  --config <SUBJECT_WORKDIR>/ses-03/pipeline.yaml \
  --run-id sub-05-ses-03
```

使用 `--runs 01 02` 可以只重建配置中指定 run 的报告。
`build-qc-report` 会从现有产物重建同一组 canonical QC 文件并覆盖旧报告，
但不会执行 pipeline stage，也不会修改 `state.sqlite` 中的任务状态。

生成后检查 `preprocessing_visual_qc.json`，并在 `qc_report.html` 中逐项查看各 run
的运动、时序、畸变校正和配准结果。

### 4. 执行到 masked beta 和最终 QC

预处理 QC 通过且目标 session 已关联有效设计矩阵后，运行 surface GLM、beta 导出和
最终 QC：

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-05 \
  --sessions 01,02,03
```

该命令会对 `--sessions` 中的值去重，再按 `batch.yaml` 的完整 session 顺序执行；
输入文本顺序不会改变执行顺序。执行前，它先预检从 `ses-01` 到最大 requested
session 的 batch 前缀，读取各 session 的实际预处理 runs、设计与 NIfTI 对齐结果以及
trial 过滤规则，再一次性固定所有 stimulus offsets。未被请求的前缀 session 只贡献
保留 trial 数，不会执行其 GLM。

例如只请求 `ses-03`，仍会把 `ses-01` 和 `ses-02` 的保留 trial 数计入前缀；因此
一次运行 `01,02,03` 与分三次运行得到相同的 `ses-03` metadata 索引。缺少任一前缀
session 的设计或预处理结果会在执行前明确失败，但不要求最大 requested session 之后的
session 已就绪。offset plan 在执行前即固定；使用 `--continue-on-error` 时，前面某个
requested session 失败也不会移动后续 session 的预定 offset。

预检通过后，命令依次完成设计验证、surface 投影、双侧 GLMsingle、beta 平滑与拼接、
`nsdgeneral` masking，并直接执行最终 `qc_report` stage。

最终文件位于每个 session 配置的 `outputs.masked_beta_dir`：

```text
<MASKED_BETA_DIR>/full/<SUBJECT>/fsaverage5/sessionXX_betas.npy
<MASKED_BETA_DIR>/full/<SUBJECT>/fsaverage5/sessionXX_metadata.npy
```

报告输出包括：

```text
qc/
├── preprocessing_visual_qc.json
├── qc_summary.json
├── qc_report.html
└── reportlets/<SUBJECT>/<SESSION>/*.svg
```

`qc_report.html` 内联全部 SVG，不依赖网络、服务端或旁路静态资源。独立 SVG 用于
定位单项问题和保留审计产物。

## 配置与执行

### Stage 语义

`--stage` 表示运行到哪个终止阶段，不表示只运行该阶段。流程从第一个必要阶段开始，
并通过状态和指纹复用已完成结果。

| Stage | 主要工作 |
|---|---|
| `convert_bids` | DICOM 转换为 BIDS |
| `bids_validate` | 正式 BIDS 验证 |
| `dicom_bids_audit` | DICOM series、BIDS run 和文件数量审计 |
| `anat_fieldmap` | `ses-01` T1 与当前 session 场图处理 |
| `freesurfer_prepare` | 检查或生成 FreeSurfer anatomy |
| `preprocess_func` | slice timing、运动、畸变校正和 2 mm 重采样 |
| `validate_design` | run、TR、时间点、编码和事件数校验 |
| `project_func_surface` | BOLD 投影到 native surface，再转换到 fsaverage5 |
| `glmsingle` | LH 和 RH 分别拟合 GLMsingle |
| `volume_to_surface` | 在 surface-first 模式中导出并平滑左右半球 beta |
| `mask_betas` | 拼接半球、选择 trial、应用 mask 并写出最终数组 |
| `qc_report` | 汇总执行状态、自动指标和预处理视觉 reportlets，生成自包含 HTML |

默认 stage 顺序由程序定义，不应通过手工移动中间文件绕过验证。

### 功能预处理

每个 run 内部按以下顺序执行：

```text
slicetimer
-> mcflirt
-> epi_reg
-> applywarp
-> mri_convert
```

`ses-01/run-01` 负责创建 subject 级 bbregister 结果。后续 session 找不到该共享
registration 时会停止，不会自动创建另一套 registration。

run 级并发由以下配置控制：

```yaml
preprocessing:
  max_parallel_runs: 6

execution:
  runner: local
  fsl_dir: /usr/local/fsl
  freesurfer_home: /usr/local/freesurfer
  max_cpus: 6
  max_memory_gb: 64
  overwrite: false

freesurfer:
  subjects_dir: /usr/local/freesurfer/subjects
```

`max_parallel_runs` 必须是正整数，且不能超过 `execution.max_cpus`。各 worker 只写自己
的 `run-XX` 目录和命令日志，所有 selected runs 完成并通过产物校验后，主进程才会
更新阶段状态。`max_memory_gb` 会被验证为正数并记录在 GLM 输入报告中，但当前不会
阻止进程超过该值；应使用作业调度器或容器限制实施硬内存上限。

工具路径来自 resolved config。旧配置省略两个 `execution` 路径字段时仍采用上述历史
默认值；新规划会把规划时的环境值显式写入配置。

### Slice timing

默认从每个 run 的 BOLD JSON 读取 `SliceTiming`，除以 TR 后生成 FSL 使用的 fraction
文件：

```yaml
preprocessing:
  slice_timing:
    mode: from_bids
```

如果研究协议提供所有 run 共享的 fraction 文件，可以使用：

```yaml
preprocessing:
  slice_timing:
    mode: fixed_file
    path: /path/to/slice_timing_fraction.txt
```

也可以在规划时传入：

```bash
fmri-agent plan-batch \
  ... \
  --slice-timing-file /path/to/slice_timing_fraction.txt
```

两种模式都会在每个 `run-XX` 目录生成 `slice_timing_fraction.txt`，并传给
`slicetimer --tcustom`。判断来源时应查看 `pipeline.yaml`，不能仅根据输出文件名判断。
同一研究批次应使用经过审核的一致策略。

### 设计矩阵与 trial

规划阶段提供设计矩阵时，流程会推导：

```yaml
glm:
  mode: surface_first
  stimdur: 3.0
  drop_last_trs: 0
  design:
    provider: external_npy
    selected_run_indices: [0, 1, 2]

beta_extraction:
  stimuli_per_run: 63
  remove_every_n: null
  start_stim_idx: 0
```

示例值 `63` 不是固定要求。`stimuli_per_run` 来自实际设计矩阵中每个 selected run 的
事件数；`drop_last_trs` 来自 BOLD volume 数减去设计矩阵行数。

`remove_every_n: null` 表示保留全部 trial。只有范式明确包含需要周期性排除的 trial
时，才将它设置为正整数。过滤后 trial 数、beta trial 维度和 metadata 索引必须完全
一致，不一致会导致 `mask_betas` 失败。

### Surface GLM 与 beta

每个预处理 run 的 BOLD 依次经过：

1. `mri_vol2surf` 投影到 LH/RH native surface。
2. `mri_surf2surf` 转换到未平滑的 fsaverage5 surface BOLD。
3. LH 和 RH 按配置顺序分别运行 GLMsingle。
4. 双侧统一选择 Type-D；任一侧缺失 Type-D 时，双侧共同选择 Type-B。
5. 每个半球的 single-trial beta 进行 4 mm FWHM 平滑。
6. 按 LH 后 RH 的顺序拼接，并执行可选 trial 过滤。
7. 按相同半球顺序拼接 `nsdgeneral` mask，写出 masked beta 和 metadata。

GLM 输入始终是未平滑 BOLD，`surface.smoothing_fwhm` 只作用于拟合后的 beta。
实际模型来源记录在 `qc/glm_execution.json` 和半球级 GLM 报告中。

### `volume_first` 兼容模式

`glm.mode: volume_first` 仍用于兼容已有配置：它先在预处理 volume 上运行一次
GLMsingle，再把 single-trial beta 投影并平滑到 surface。新规划默认使用
`surface_first`，即先投影 BOLD、再按半球拟合；除非已经独立验证结果契约，不应在同一
研究批次中混用两种模式。

## 输出与 QC

### 默认目录

按 `plan-batch` 生成的配置完成相应 stages 后，默认布局如下。除共享预处理目录外，
每个 session 保留独立输出和审计文件：

```text
<SUBJECT_WORKDIR>/
├── batch.yaml
├── batch_manifest.tsv
├── batch_run_<stage>.json
├── batch_glm_sessions.json
├── preproc/<SUBJECT>/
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

`batch_glm_sessions.json` 固定写在 `batch.yaml` 同级目录；其余 session 产物路径以
对应 `pipeline.yaml` 的 `outputs` 配置为准。

### 主要 QC 与产物

| 阶段 | 报告或产物 |
|---|---|
| 配置 | `resolved_pipeline.<run-id>.yaml`、`config_validation.json` |
| Batch GLM | `batch_glm_sessions.json` 中的固定 `offset_plan` 与逐 session 结果 |
| BIDS | `bids_validation.json`、`dicom_bids_audit.json` |
| 功能预处理 | `preprocess_func_execution.json`、逐 run 命令日志与预处理 NIfTI |
| 设计矩阵 | `design_validation.json`、BIDS `events.tsv` |
| Surface BOLD | `functional_surface_projection.json`、`*.func.fs5.nii.gz` |
| GLMsingle | `glm_input_validation.json`、`glm_execution*.json`、模型 `.npy` |
| Surface beta | `surface_validation.json`、左右半球原始与平滑 beta |
| Masked beta | `sessionXX_betas.npy`、`sessionXX_metadata.npy` |
| 汇总 QC | `preprocessing_visual_qc.json`、`qc_summary.json`、自包含 `qc_report.html` 与 SVG reportlets |

### 预处理视觉 QC

最终 HTML 按处理顺序组织以下检查：

| 部分 | 内容 |
|---|---|
| T1 | 原始与脑提取结果、GM/WM mask 轮廓、FreeSurfer white/pial 边界 |
| 场图 | magnitude 背景上的 rad/s fieldmap |
| Slice timing | 同一时间点校正前后及绝对差异 |
| 运动校正 | MCFLIRT 平移、旋转、Power FD 与校正前后快照 |
| SDC | native mean EPI 上的 voxel-shift 场、位移分位数和绝对位移极值 |
| BOLD→T1 配准 | 21 个共用切点、独立稳健亮度、WM 轮廓和悬停 1 秒 flicker |
| 重采样 | 高分辨率配准结果与最终 2 mm 数据 |
| 时序质量 | FD、DVARS、global signal、carpet plot 与 voxelwise tSNR |
| Surface BOLD | 实际 LH/RH 投影结果的 tSNR、覆盖率及 inflated lateral/medial 视图 |
| 执行状态 | stage 完成状态和错误信息 |

Power FD 使用 MCFLIRT 的前三列旋转参数、后三列平移参数和 50 mm 头部半径计算。
报告中的 `0.5 mm` 仅为视觉参考线；DVARS 保留 BOLD intensity units。所有指标均为
描述性 QC，不会自动给出科学意义上的通过或失败结论。报告顶部始终标记
`Visual review required`，执行成功也不能替代人工影像检查。

### 合成 QC 示例

下列 reportlets 完全由固定随机种子的合成时间序列、解析生成的 EPI/WM 体积和标准
`fsaverage5` 模板上的合成 tSNR 构建，不包含参与者扫描、指标、路径或采集元数据。
图片只演示报告布局和判读模式，不代表任何实际数据集的质量。

<table>
  <tr>
    <td width="50%" align="center" valign="top">
      <a href="docs/assets/qc-temporal-synthetic.png">
        <img src="docs/assets/qc-temporal-synthetic.png" width="100%" alt="Synthetic temporal QC">
      </a>
      <br><strong>Temporal stability</strong>
      <br><sub>FD、DVARS、global signal 与 carpet plot；检查尖峰、漂移和同步条纹。</sub>
    </td>
    <td width="50%" align="center" valign="top">
      <a href="docs/assets/qc-surface-synthetic.png">
        <img src="docs/assets/qc-surface-synthetic.png" width="100%" alt="Synthetic surface tSNR QC">
      </a>
      <br><strong>Surface tSNR</strong>
      <br><sub>标准模板上的合成 tSNR；检查大面积低信号和半球不对称。</sub>
    </td>
  </tr>
  <tr>
    <td colspan="2" align="center" valign="top">
      <a href="docs/assets/qc-registration-synthetic.png">
        <img src="docs/assets/qc-registration-synthetic.png" width="92%" alt="Synthetic EPI to T1 registration QC">
      </a>
      <br><strong>BOLD-to-T1 registration</strong>
      <br><sub>合成 EPI 与 white-matter 轮廓的 21-cut 检查；关注边界贴合、方向和覆盖。</sub>
    </td>
  </tr>
</table>

最终 beta 数组的语义为：

```text
(N_mask_vertices, N_retained_trials)
```

第一维是按 LH 后 RH 拼接后保留的 mask vertices，第二维是按 run 和 trial 顺序排列的
single-trial beta。metadata 记录 resolved config 中的 batch 全局刺激索引。
`run-glm-sessions` 按完整 batch 前缀累计每个 session 过滤后的 trial 数，因此同一
session 无论与前序 sessions 一起运行还是单独运行都会得到相同索引。预定范围记录在
`batch_glm_sessions.json` 的 `offset_plan` 中。

`state.sqlite` 保存 stage 状态和输入输出指纹。`logs/commands.jsonl` 以及
`logs/preprocess_func/.../run-XX.commands.jsonl` 保存外部命令、退出码、耗时和输出。

## 状态与恢复

### 查询状态

`run-batch` 的 run-id 格式为 `<SUBJECT>-<SESSION>`；`run-glm-sessions` 会追加 `-glm`。
例如，查询预处理任务可以使用：

```bash
fmri-agent status \
  --config <SUBJECT_WORKDIR>/ses-03/pipeline.yaml \
  --run-id sub-05-ses-03
```

终端在 `applywarp` 或 GLMsingle 等长步骤期间可能没有新输出。判断任务状态时应同时
检查 `fmri-agent status`、JSONL 日志和实际进程。

### 断点恢复

普通中断恢复应保持原目标，让状态和签名自动复用已经完成的 stages：

```bash
fmri-agent resume \
  --config <SUBJECT_WORKDIR>/ses-03/pipeline.yaml \
  --stage preprocess_func \
  --run-id sub-05-ses-03
```

普通续跑不要添加 `--from-stage`。如果 `run-glm-sessions` 中断，应重新运行同一条
`run-glm-sessions` 命令；它会重建相同的 batch 全局 offset plan，并通过状态和签名
复用已经完成的工作。

保持以下配置可让完整产物被复用：

```yaml
execution:
  overwrite: false
```

对于不属于 multi-session batch 的 standalone session，预处理已完成后可以显式从设计
验证进入 GLM：

```bash
fmri-agent resume \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --from-stage validate_design \
  --stage qc_report \
  --auto-runs \
  --run-id sub-05-ses-01
```

multi-session batch 不使用这条直接命令，应使用 `run-glm-sessions` 计算 batch 全局
offset。

`--from-stage validate_design` 表示显式设置依赖链边界，并且执行链包含
`validate_design`；它不表示“从该 stage 之后继续”。相同边界和签名的结果仍可复用；
需要重建某个 stage 时再使用 `--force <STAGE>`。

`--force <STAGE>` 会明确使对应阶段重新执行。普通续跑不应随意使用 `--force`，否则
可能重复计算已经完成的 run。

如果 SQLite 显示 `running`，但主进程和子进程都不存在，应先检查最后一条命令日志和
部分产物。零字节或未通过阶段校验的输出不会作为完整结果复用。

### 长任务运行

服务器上建议使用作业调度器或 `tmux`：

```bash
tmux new-session -s fmri-subject
# 在 tmux 中执行 fmri-agent run-batch、run 或 resume
# 按 Ctrl-b d 分离
tmux attach-session -t fmri-subject
```

单个高分辨率 run 的内存和磁盘需求取决于 volume 数、插值空间和工具版本。批量运行前
应先用一个完整 session 测量峰值资源，再设置并发数。

## 高级用法

### 延后关联设计矩阵

设计尚未准备好时，可以省略 `plan-batch --design-root`，先运行到功能预处理：

```bash
fmri-agent plan-batch \
  --data-root <SUBJECT_DICOM_SESSIONS> \
  --workdir <SUBJECT_WORKDIR> \
  --subject sub-05 \
  --freesurfer-subject sub05 \
  --anatomy-session ses-01

fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>

fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage preprocess_func
```

设计文件准备好后执行：

```bash
fmri-agent attach-design \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --design-root <DESIGN_ROOT>

fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage bids_validate \
  --force bids_validate

fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-05 \
  --sessions 01,02,03
```

`attach-design` 会更新配置并在 BIDS session 已存在时写入 `events.tsv`。因此需要重新
执行 BIDS 验证，但不会重做未变化的影像预处理。`preprocess_func` 不依赖设计矩阵；
从 `validate_design` 开始的所有 GLM 相关 stages 都要求设计已经关联并通过检查。

### 处理指定 sessions 的 GLM

当 selected sessions 已完成预处理且设计矩阵有效时，可以使用：

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-05 \
  --sessions 03,04,05
```

该命令先预检到最大 requested session 为止的完整 batch 前缀并固定全局 offsets，
随后只对 requested sessions 完成设计验证、surface 投影、GLMsingle、beta 平滑、
masking 和最终 QC。未请求的前序 sessions 不执行 GLM，但其保留 trial 数仍计入
metadata 前缀。

### 单 session 规划

只有一次采集时可以直接生成单 session 配置：

```bash
fmri-agent plan \
  --data <RAW_DICOM_DIR> \
  --workdir <SESSION_WORKDIR> \
  --subject sub-05 \
  --session ses-01 \
  --design <SESSION_DESIGN.npy> \
  --runs 01 02 03 \
  --freesurfer-subject sub05
```

如果只运行到 `preprocess_func`，可以省略 `--design`。进入 `validate_design` 或后续
GLM stages 前必须在 `pipeline.yaml` 中补齐并验证设计配置；`attach-design` 只适用于
batch。

随后先验证配置，再运行：

```bash
fmri-agent validate \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --stage qc_report

fmri-agent run \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --stage qc_report \
  --run-id sub-05-ses-01
```

单独处理 `ses-02` 及以后 session 时，配置必须使用
`anatomical.t1_selector.strategy: shared_session_preprocessed`，并指向 `ses-01` 的
T1、解剖衍生产物和 subject 级 `reg_output`。
需要跨多个 sessions 保持 batch 全局 stimulus index 时，应改用 batch 规划和
`run-glm-sessions`，不要分别运行多份 standalone 配置。

### 可信基准结果验证

配置可以在执行前单独验证：

```bash
fmri-agent validate \
  --config <PIPELINE_YAML> \
  --stage preprocess_func
```

如果研究项目维护了经过审核的预处理基准数据，可以逐文件比较 selected runs：

```bash
fmri-agent verify-reference \
  --config <PIPELINE_YAML> \
  --reference-preproc-root <TRUSTED_PREPROC_ROOT>
```

命令以非零退出码报告不一致，并将 SHA-256 比较结果写入 QC JSON。基准比较是额外的
一致性检查，不能替代新数据的影像 QC。

## 数据安全

- DICOM 输入保持只读。流水线产物写入配置指定的 outputs；例外是
  `freesurfer.mode: recon_all`，其重建结果写入 `freesurfer.subjects_dir`，该目录
  可以位于 workdir 外。
- `pipeline.yaml`、manifest 和命令日志可能包含受限数据路径，不等同于匿名化产物。
- 报告问题前应去除 subject 身份信息，并审核配置、日志和影像 metadata。
- 不要将未审查的 DICOM、日志或中间影像提交到 Git。

## 开发与贡献

查看完整命令参数：

```bash
fmri-agent <COMMAND> --help
```

安装开发依赖并运行检查：

```bash
python -m pip install -e '.[glm,dev]'
python -m pytest
ruff check fmri_pipeline tests
black --check fmri_pipeline tests
```

提交变更前应运行与修改范围对应的测试。涉及科学参数、stage 顺序、输出路径或配置
schema 的变更，应在 PR 中明确说明行为影响和验证方式。

报告问题时请提供去标识化后的 `pipeline.yaml`、工具版本、run-id、相关 QC JSON 和
最后一条命令日志。

## 许可证

本项目采用 [MIT License](LICENSE)。
