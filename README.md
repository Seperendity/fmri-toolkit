# fMRI Toolkit

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)
[![Tested with FreeSurfer 6.0.0](https://img.shields.io/badge/tested-FreeSurfer%206.0.0-green.svg)](https://surfer.nmr.mgh.harvard.edu/)
[![Tested with FSL 6.0.5](https://img.shields.io/badge/tested-FSL%206.0.5-orange.svg)](https://fsl.fmrib.ox.ac.uk/fsl/)

面向视觉任务 fMRI 的配置驱动、可复现端到端处理工具。当前版本在保留原始处理
脚本科学参数和核心输出行为的基础上，将分散脚本整合为可审计、可恢复，并适合
多 session 批处理的统一流水线。

> [!IMPORTANT]
> 当前版本为 `0.1.0` 研究软件。对新扫描协议、设备或被试批次，应在批量运行前完成
> BIDS、配准、设计矩阵和 beta 输出 QC；“流程完成”不替代科学有效性审核。

## 导航

- [安装](#安装)
- [快速开始](#快速开始)
- [Multi-session 流程](#multi-session-流程)
- [单 session 规划](#单-session-规划)
- [输出与 QC](#输出与-qc)
- [校验参考结果](#校验参考结果)
- [长任务运行与故障恢复](#长任务运行与故障恢复)
- [开发与贡献](#开发与贡献)
- [许可证](#许可证)

## 为什么使用

- **配置即协议**：每个 session 的科学参数、输入选择和输出位置集中保存在
  `pipeline.yaml`，减少脚本内硬编码和人工路径错误。
- **可靠续跑**：任务状态、输入、实现和工具链指纹共同决定结果能否复用；已完成且
  输出未变化的阶段自动跳过，参数变化时相关阶段重新计算。
- **分阶段 QC**：BIDS 审计、预处理产物、设计矩阵对齐、GLM 输入和 beta 输出均有
  独立检查点，长时间计算前先阻断不一致输入。
- **多 session 编排**：自动管理 session 顺序、共享 T1/registration、run 映射和
  GLM 到 masked beta 的批量执行。
- **可验证复现**：支持固定 slice timing、结构化命令日志、SQLite 状态记录和历史
  预处理产物的逐文件 SHA-256 对照。

```mermaid
flowchart LR
    dicom["DICOM"] --> config["发现数据、生成并确认配置"]
    config --> bids["BIDS 转换、验证与审计"]
    bids --> anat["T1 与场图预处理"]
    anat --> fs["FreeSurfer 准备"]
    fs --> preproc["功能预处理<br/>时序、运动、畸变校正与 2 mm 重采样"]
    preproc --> design_qc{"设计、run 与 TR 对齐"}
    design_qc --> native["每个 run 投影到<br/>LH/RH native surface"]
    native --> fs5bold["mri_surf2surf<br/>未平滑 fsaverage5 BOLD"]
    fs5bold --> lhglm["LH GLMsingle"]
    fs5bold --> rhglm["RH GLMsingle"]
    lhglm --> lhbeta["LH single-trial beta"]
    rhglm --> rhbeta["RH single-trial beta"]
    lhbeta --> smooth["各半球 4 mm FWHM"]
    rhbeta --> smooth
    smooth --> merge["LH 后 RH 拼接"] --> trials["按 beta_extraction 配置过滤 trial"]
    trials --> mask["nsdgeneral mask"] --> output["masked beta 与 metadata"]
    output --> qc["汇总 QC"]
```

推荐使用 multi-session batch。每个 session 保留独立配置、日志、状态和 QC；同一
subject 的预处理数据、FreeSurfer registration 和 ROI 使用共享目录。

## 安装

### Python 包

```bash
conda activate fmri
python -m pip install -e '.[glm]'
fmri-agent --help
```

开发环境使用：

```bash
python -m pip install -e '.[glm,dev]'
```

`fmri-agent` 等价于 `python -m fmri_pipeline.cli`。

### 外部工具

这些工具不会由 pip 安装，必须在运行环境中可用：

| 工具 | 要求或已验证版本 | 用途 |
|---|---|---|
| Python | `>=3.9` | CLI 与 Python stages |
| dcm2niix / dcm2bids | 可执行文件在 `PATH` | DICOM 元数据发现与 BIDS 转换 |
| BIDS Validator | `1.15.0` | 正式 BIDS 校验 |
| FSL | 已验证 `6.0.5` | BET、FAST、场图、运动和畸变校正 |
| FreeSurfer | 已验证 `6.0.0` | bbregister、surface 投影与平滑 |
| GLMsingle | 安装 `glm` extra | single-trial beta 估计 |

默认运行环境预期 FSL 位于 `/usr/local/fsl`，FreeSurfer 位于
`/usr/local/freesurfer`；不同安装位置应先确认 CLI 能正确发现工具和
`SUBJECTS_DIR`。

## 快速开始

下面是推荐的 multi-session 主路径。尖括号内容必须替换成实际路径或标识：

```bash
# 1. 发现数据并生成 batch/session 配置
fmri-agent plan-batch \
  --data-root <SUBJECT_RAW_ROOT> \
  --workdir <SUBJECT_WORKDIR> \
  --subject <SUBJECT> \
  --freesurfer-subject <FREESURFER_SUBJECT> \
  --anatomy-session ses-01

# 2. 人工检查 batch_manifest.tsv 后确认
fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>

# 3. 从 DICOM/BIDS 一直运行到预处理 fMRI，停在 GLM 前
fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage preprocess_func
```

设计矩阵准备好后，使用 `attach-design`，再运行到 `mask_betas`。完整参数、QC 门和
分步命令见下文；首次使用不要跳过配置及 `batch_manifest.tsv` 的人工检查。

## Multi-session 流程

以下命令中的路径均为示例。原始数据根目录下的每个一级子目录代表一次采集。

### 1. 生成计划

```bash
fmri-agent plan-batch \
  --data-root <SUBJECT_RAW_ROOT> \
  --workdir <SUBJECT_WORKDIR> \
  --subject sub-05 \
  --dataset-id visual-study \
  --author Visual-Lab \
  --freesurfer-subject sub05 \
  --anatomy-session ses-01 \
  --slice-timing-file /cy/data/bids/tcustom_epi.txt
```

重要参数：

| 参数 | 作用 |
|---|---|
| `--data-root` | 包含该 subject 所有原始采集目录的根目录 |
| `--workdir` | batch 配置、状态、日志和全部新结果的保存目录 |
| `--subject` | BIDS subject，例如 `sub-05` |
| `--freesurfer-subject` | `$SUBJECTS_DIR` 中已有的重建名称，例如 `sub05` |
| `--anatomy-session` | T1 来源 session；只有首次采集 T1 时指定 `ses-01` |
| `--slice-timing-file` | 固定 tcustom 文件；严格复现原脚本时必须指定 |
| `--runs` | 可选，只处理指定 run，例如 `--runs 01 02 03 04`；默认自动发现全部 |
| `--design-root` | 可选，设计矩阵已准备好时可在规划阶段直接指定 |

`plan-batch` 按采集时间分配 `ses-01...ses-NN`，生成：

```text
<SUBJECT_WORKDIR>/
├── batch.yaml
├── batch_manifest.tsv
├── preproc/<SUBJECT>/
│   ├── reg_output/
│   ├── ROIs/
│   └── ses-XX/run-XX/
└── ses-XX/                  # session 工作目录，不是预处理影像目录
    ├── pipeline.yaml
    ├── run_manifest.json
    ├── state.sqlite
    ├── logs/
    └── qc/
```

以上结构仅适用于 `plan-batch`。使用单 session 的 `plan` 时，
`<SESSION_WORKDIR>` 本身就是 session 工作目录，不会再创建顶层 `ses-XX/`：

```text
<SESSION_WORKDIR>/
├── pipeline.yaml
├── run_manifest.json
├── state.sqlite
├── logs/
├── qc/
└── preproc/<SUBJECT>/ses-XX/run-XX/
```

### 2. 核对并确认

先检查 `batch_manifest.tsv` 中的 session 顺序、run 映射、T1 来源和设计状态，再执行：

```bash
fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>
```

`confirm-batch` 只记录人工确认，不执行影像处理。未确认的 batch 不能运行。

### 3. 分阶段预处理

```bash
fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage dicom_bids_audit

fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage anat_fieldmap

fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage preprocess_func
```

`--stage` 指定终止阶段，不是“只执行这一个阶段”。`run-batch` 从第一个阶段
运行到该终点；已通过且输入未变化的阶段会复用。因此也可以只执行：

```bash
fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage preprocess_func
```

该命令会依次覆盖包括 `dicom_bids_audit` 在内的全部必要上游阶段，直到
`preprocess_func`。前面的三个命令分开运行只是为了设置 QC 检查点，并非必须。
`run-batch` 不提供 `--from-stage`；单 session 的 `run/resume` 才能显式指定起点。

预处理目录与原始脚本一致：

```text
<SUBJECT_WORKDIR>/preproc/<SUBJECT>/
├── reg_output/          # 仅 ses-01/run-01 生成，所有 session 共享
├── ROIs/                # subject 级共享
├── ses-01/run-XX/
├── ses-02/run-XX/
└── ses-NN/run-XX/
```

后续 session 如果找不到 `ses-01/run-01` 生成的 `reg_output` 会直接失败，不会自行
生成或覆盖另一套 registration。功能预处理支持有界 run 级并发；每个 run 内部仍按
`slicetimer -> mcflirt -> epi_reg -> applywarp -> mri_convert` 顺序执行。配置示例：

```yaml
preprocessing:
  max_parallel_runs: 6
execution:
  max_cpus: 6
```

`max_parallel_runs` 默认是 `1`，且不能超过 `execution.max_cpus`。并发 worker 只写各自
的 `run-XX` 目录和独立命令日志；`state.sqlite` 仍由主线程在全部 run 完成并通过产物
校验后统一更新。每个 run 的命令日志位于
`logs/preprocess_func/<SUBJECT>/<SESSION>/run-XX.commands.jsonl`，阶段完成后汇总报告写入
`qc/preprocess_func_execution.json`。`ses-01/run-01` 是唯一会写 `reg_output` 的 worker，
其他 run 不依赖这些 registration 完成自身的体积预处理；surface 阶段必须等待
registration 完整。

### 4. 中断后续跑

```bash
fmri-agent resume \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --from-stage preprocess_func \
  --stage preprocess_func \
  --run-id <PIPELINE_RUN_ID>
```

`PIPELINE_RUN_ID` 是任务状态标识，不是影像 `run-01`。不指定时使用该配置状态库中
最近一次任务。程序按 run 编号检查核心预处理产物；完整 run 自动跳过，不完整 run
从头处理。

续跑时必须保持：

```yaml
execution:
  overwrite: false
```

不要添加 `--force preprocess_func`，否则完整 run 也会重新处理。`--force <STAGE>`
仅用于明确需要重建某个阶段时。

查看状态：

```bash
fmri-agent status \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --run-id <PIPELINE_RUN_ID>
```

### 5. 挂载设计矩阵

支持 `sub-05_ses-01.npy`、`ses-01.npy`、`session_01.npy`、`session-01.npy`
或 `01.npy` 等命名。

```bash
fmri-agent attach-design \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --design-root <DESIGN_ROOT>

fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage bids_validate \
  --force bids_validate

fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --stage validate_design
```

`attach-design` 校验 run 数、时间点、事件编码和 `drop_last_trs`，并写入
`events.tsv`。因此需要强制重新执行一次 `bids_validate`，但不会重做影像预处理。

### 6. 执行 GLM 到 masked beta

默认模式是 `surface_first`，复现历史脚本的有效计算路径：
`volume_to_fs_ours_funcdata.py -> GetGLM_beta_test_typeA.py -> smooth_fs.py -> save_beta_from_fs5.py`。
它先把每个 run 的预处理 BOLD 投影到 fsaverage5，再对 LH、RH 分别运行
GLMsingle。GLM 使用未平滑的 `*.func.fs5.nii.gz`，不生成也不使用功能数据的
4 mm 平滑副本。beta 估计完成后才进行 4 mm 平滑、左右半球拼接，再按
`beta_extraction` 选择性过滤 trial，最后应用 `nsdgeneral` mask。也就是说，
`surface.smoothing_fwhm` 只控制 GLM 后的 beta 平滑。

关键配置如下。旧配置没有 `glm.mode` 时，加载后也会规范化为 `surface_first`：

```yaml
glm:
  mode: surface_first
  hemispheres: [lh, rh]                # 固定 LH 后 RH
  fallback_model: typeb_if_typed_missing
  stimdur: 3.0
  drop_last_trs: 0                    # 示例；必须按 BOLD volumes 与设计行数推导
  options:
    wantlibrary: true
    wantglmdenoise: true
    wantfracridge: true
surface:
  space: fsaverage5
  smoothing_fwhm: 4.0
  functional_projection:
    interpolation: trilin
    projection_fraction: 0.5
    cortex_only: true
    smooth_before_glm: false
  filename_style: legacy_underscore
beta_extraction:
  stimuli_per_run: 63                 # 每个 run 的 single-trial beta 数
  remove_every_n: null                # null 表示保留全部；历史按键 trial 可设为 21
  start_stim_idx: 0                   # 多 session 数据集中的连续起始索引
```

`stimuli_per_run × run 数` 必须等于 surface beta 的 trial 维度。比如 12 个 run、每 run
63 个 trial 时应得到 756 列；若使用历史 105-trial 设计并每 21 个删除一次，则应显式设置
`stimuli_per_run: 105` 和 `remove_every_n: 21`。配置不匹配会在 `mask_betas` 阶段失败，
不会静默截断数据。

#### 分步运行：先投影功能数据

```bash
fmri-agent resume \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --from-stage project_func_surface \
  --stage project_func_surface \
  --run-id <PIPELINE_RUN_ID>
```

该阶段对每个 run 执行原脚本相同的 `mri_vol2surf`（`trilin`、
`projfrac=0.5`、`--noreshape --cortex`）和 `mri_surf2surf`，主要输出为：

```text
<SURFACE_DIR>/functional/<SUBJECT>/<SESSION>/run-XX/
├── lh.func.nativesurface.nii.gz
├── rh.func.nativesurface.nii.gz
├── lh.func.fs5.nii.gz          # LH GLM 输入
└── rh.func.fs5.nii.gz          # RH GLM 输入
```

#### 分步运行：只运行 GLMsingle

确认功能投影阶段通过后执行：

```bash
fmri-agent resume \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --from-stage glmsingle \
  --stage glmsingle \
  --run-id <PIPELINE_RUN_ID>
```

该命令按 `lh -> rh` 顺序运行两个独立 GLMsingle fit，不执行后续 beta 导出、平滑和
masking。每个 surface 文件通过 `nibabel.get_fdata()` 以 float64 加载，`squeeze()`
为 `(vertices, time)`，再从末尾删除 `glm.drop_last_trs`。TR 从 BOLD JSON 的
`RepetitionTime` 读取并要求为历史值 1.5 秒。

GLMsingle 参数与原脚本一致：

| 配置 | 历史行为 |
|---|---|
| `glm.design.path` | session 设计矩阵 `.npy` |
| `glm.design.selected_run_indices` | BIDS run 到设计矩阵 run 轴的映射 |
| `glm.stimdur` | 3.0 秒 |
| `glm.drop_last_trs` | `BOLD volumes - design rows`；由实际 session 对齐结果确定，不是固定为 2 |
| `wantlibrary` | `1`，启用候选 HRF library |
| `wantglmdenoise` | `1`，启用 GLMdenoise |
| `wantfracridge` | `1`，启用 fractional ridge regression |
| `wantfileoutputs` | `[0, 1, 0, 1]` |
| `wantmemoryoutputs` | `[0, 0, 0, 1]` |

输出分别位于：

```text
<GLM_DIR>/GLMsingle_outputs_lhfs5/full/<SUBJECT>/func1pt8mm/<SESSION>/
<GLM_DIR>/GLMsingle_outputs_rhfs5/full/<SUBJECT>/func1pt8mm/<SESSION>/
```

Type-D 存在时，`TYPED_FITHRF_GLMDENOISE_RR.npy` 的 `betasmd` 形状通常为
`(10242, 1, 1, N_trials)`。例如 `(10242, 1, 1, 420)` 中：

| 维度 | 含义 |
|---|---|
| `10242` | fsaverage5 单侧半球的顶点数 |
| 第一个 `1` | FreeSurfer surface NIfTI 的占位 Y 维 |
| 第二个 `1` | FreeSurfer surface NIfTI 的占位 Z 维 |
| `420` | 按 run 顺序拼接的 single-trial beta 数，4 run × 105 trial |

第四维不是 BOLD 时间点数，也不是条件列数；每次 trial 都有一个独立 beta。

#### 运行完整 GLM 到 masked beta

单个 session：

```bash
fmri-agent run \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --from-stage validate_design \
  --stage mask_betas \
  --auto-runs \
  --run-id <PIPELINE_RUN_ID>
```

实际阶段链为：

```text
validate_design
-> project_func_surface
-> glmsingle                 # LH 和 RH 分别拟合
-> volume_to_surface         # surface-first 下负责导出 beta 和 4 mm 平滑
-> mask_betas                # LH 后 RH、可选 trial 过滤、nsdgeneral mask
```

`volume_to_surface` 名称为兼容既有 CLI 保留；在默认 surface-first 模式下，它不会再把
体积 beta 投射到表面。它优先使用两侧 Type-D；只要任一侧 Type-D 缺失，就与历史
`smooth_fs.py` 一样让两侧共同回退到 Type-B。所用模型会记录在
`qc/glm_execution.json` 和各半球报告的 `model_source` 中；Type-B fallback 是明确的模型
选择，不应当作 Type-D 的字节或数值等价物。输出文件名保持历史下划线形式：

```text
<SURFACE_DIR>/full/<SUBJECT>/lh.betas_sessionXX.fs5.nii.gz
<SURFACE_DIR>/full/<SUBJECT>/rh.betas_sessionXX.fs5.nii.gz
<SURFACE_DIR>/full/<SUBJECT>/lh.betas_sessionXX.fs5_sm.nii.gz
<SURFACE_DIR>/full/<SUBJECT>/rh.betas_sessionXX.fs5_sm.nii.gz
<MASKED_BETA_DIR>/full/<SUBJECT>/fsaverage5/sessionXX_betas.npy
<MASKED_BETA_DIR>/full/<SUBJECT>/fsaverage5/sessionXX_metadata.npy
```

多个 session：

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-03 \
  --sessions 07,09,10,14,22,23,29,36,41
```

该命令自动发现已完成 run，并按上述完整阶段链逐个 session 运行；metadata 的
`start_stim_idx/end_stim_idx` 在指定 session 集合内连续累计。

如需保留之前的体积 GLM 路径，必须在 YAML 中显式设置 `glm.mode: volume_first`。
此模式生成 `(X, Y, Z, N_trials)`（例如 `(90, 108, 128, 420)`）体积 beta，再投射
beta 到表面；它作为兼容模式保留，但不是默认模式，也不是历史 masked beta 的生成路径。

## 单 session 规划

只有一次采集时可使用：

```bash
fmri-agent plan \
  --data <RAW_DICOM_DIR> \
  --workdir <SESSION_WORKDIR> \
  --subject sub-05 \
  --session ses-01 \
  --design <SESSION_DESIGN.npy> \
  --runs 01 02 03 04 \
  --freesurfer-subject sub05 \
  --slice-timing-file /cy/data/bids/tcustom_epi.txt
```

单 session 最好在 `plan` 时通过 `--design` 提供设计矩阵；`attach-design` 当前只面向
batch。若规划时省略设计，必须在运行 `validate_design` 前补齐 `glm.design`、
`glm.drop_last_trs`、`beta_extraction` 和相应 review 状态，并再次执行
`fmri-agent validate`。

单独处理 `ses-02` 及以后 session 时，还必须把 `anatomical.t1_selector` 配置为
`shared_session_preprocessed`，并指向 `ses-01` 的 T1、解剖衍生产物和 subject 级
`preproc/<subject>/reg_output`。后续 session 仍会独立处理自己的场图和功能数据。

## 输出与 QC

每个 session 的 `pipeline.yaml`、`state.sqlite`、`logs/` 和 `qc/` 构成最小审计单元。
常用报告如下：

| 阶段 | 主要报告或产物 |
|---|---|
| BIDS | `bids_validation.json`、`dicom_bids_audit.json` |
| 功能预处理 | `preprocess_func_execution.json`、各 run 的 `f_downsampled.nii.gz` |
| 设计矩阵 | `design_validation.json`、BIDS `events.tsv` |
| surface BOLD | `functional_surface_projection.json`、`*.func.fs5.nii.gz` |
| GLMsingle | `glm_input_validation.json`、`glm_execution*.json`、Type-B/Type-D `.npy` |
| beta surface | `surface_validation.json`、左右半脑原始与 4 mm 平滑 beta |
| masked beta | `sessionXX_betas.npy`、`sessionXX_metadata.npy` |

`state.sqlite` 记录 stage 状态和输入/输出指纹；JSONL 日志记录外部命令、退出码、耗时、
stdout 与 stderr。由于命令使用捕获输出，终端可能在长步骤期间保持安静，应使用
`fmri-agent status`、结构化日志和实际进程共同判断进度。

## 校验参考结果

校验配置：

```bash
fmri-agent validate --config <PIPELINE_YAML> --stage preprocess_func
```

与历史预处理结果逐文件比较：

```bash
fmri-agent verify-reference \
  --config <PIPELINE_YAML> \
  --reference-preproc-root <REFERENCE_PREPROC_ROOT>
```

验证失败会返回非零退出码，并将详细 SHA-256 结果写入 QC JSON。

## 长任务运行与故障恢复

GLMsingle、`applywarp` 等任务可能运行数小时。交互式服务器上建议使用调度器或
`tmux`，不要假设 notebook、IDE 或自动化代理中的 `nohup` 子进程一定能在会话结束后
存活：

```bash
tmux new-session -s fmri-subject
# 在 tmux 内执行 fmri-agent run/resume 命令
# Ctrl-b d 分离；稍后重新连接：
tmux attach-session -t fmri-subject
```

查看 stage 状态：

```bash
fmri-agent status \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --run-id <PIPELINE_RUN_ID>
```

若 SQLite 显示 `running`，但对应主进程和子进程都不存在，说明任务曾被异常终止；
先检查最后一条 JSONL 日志和部分产物。零字节或不完整的 stage 输出不能复用，可从该
stage 重启并显式使用 `--force <STAGE>`。不要为普通预处理续跑随意添加
`--force preprocess_func`，否则已完成 run 也会重新计算。

## 运行约束

- 严格复现原脚本时使用固定 `--slice-timing-file`；默认 BIDS timing 模式属于另一种科学参数选择。
- `ses-01/run-01` 是唯一允许创建 subject 级 bbregister 的输入。
- 原始 DICOM 只读；workdir 可能包含受限数据，不等同于匿名化。
- 不建议使用 `--stage all`；应按 QC 门逐段执行。
- 单 run 建议预留 64 GB RAM 和至少 20 GB 磁盘；batch 默认按 session 串行。

## 开发与贡献

- [标准处理协议](STANDARD_PROCESSING_PROTOCOL.md)
- 查看全部参数：`fmri-agent <COMMAND> --help`

```bash
python -m pip install -e '.[glm,dev]'
python -m pytest
ruff check fmri_pipeline tests
black --check fmri_pipeline tests
```

提交变更前应运行与修改范围对应的测试，并在 PR 中说明科学参数、输出路径或兼容性是否
发生变化。报告问题时请附上去标识化后的 `pipeline.yaml`、工具版本、run-id、相关 QC
JSON 和最后一条命令日志；不要上传含受试者身份信息的 DICOM 或未审查日志。

## 许可证

本项目采用 [MIT License](LICENSE)。
