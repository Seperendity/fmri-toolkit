# fMRI Toolkit

[![Python 3.9+](https://img.shields.io/badge/python-3.9.21-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![FreeSurfer](https://img.shields.io/badge/FreeSurfer-6.0.0-green.svg)](https://surfer.nmr.mgh.harvard.edu/)
[![FSL](https://img.shields.io/badge/FSL-6.0.5-orange.svg)](https://fsl.fmrib.ox.ac.uk/fsl/)

面向视觉任务 fMRI 的配置驱动、可复现端到端处理工具。当前版本在保留原始处理
脚本科学参数和核心输出行为的基础上，将分散脚本整合为可审计、可恢复，并适合
多 session 批处理的统一流水线。

核心优势：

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
    smooth --> merge["LH 后 RH 拼接"] --> trials["每 run 删除按键 trial"]
    trials --> mask["nsdgeneral mask"] --> output["masked beta 与 metadata"]
    output --> qc["汇总 QC"]
```

推荐使用 multi-session batch。每个 session 保留独立配置、日志、状态和 QC；同一
subject 的预处理数据、FreeSurfer registration 和 ROI 使用共享目录。

## 安装

依赖 Python 3.9+、dcm2bids/dcm2niix、FSL、FreeSurfer 和 BIDS Validator。

```bash
conda activate fmri
python -m pip install -e .
fmri-agent --help
```

`fmri-agent` 等价于 `python -m fmri_pipeline.cli`。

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
生成或覆盖另一套 registration。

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
4 mm 平滑副本。beta 估计完成后才进行 4 mm 平滑、左右半球拼接、删除按键 trial，
最后应用 `nsdgeneral` mask。也就是说，`surface.smoothing_fwhm` 只控制 GLM 后的
beta 平滑。

关键配置如下。旧配置没有 `glm.mode` 时，加载后也会规范化为 `surface_first`：

```yaml
glm:
  mode: surface_first
  hemispheres: [lh, rh]                # 固定 LH 后 RH
  fallback_model: typeb_if_typed_missing
  stimdur: 3.0
  drop_last_trs: 2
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
```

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
| `glm.drop_last_trs` | 每个 run 末尾删除 2 个 TR |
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

其中 `TYPED_FITHRF_GLMDENOISE_RR.npy` 的 `betasmd` 形状通常为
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
  --auto-runs
```

实际阶段链为：

```text
validate_design
-> project_func_surface
-> glmsingle                 # LH 和 RH 分别拟合
-> volume_to_surface         # surface-first 下负责导出 beta 和 4 mm 平滑
-> mask_betas                # LH 后 RH、trial 删除、nsdgeneral mask
```

`volume_to_surface` 名称为兼容既有 CLI 保留；在默认 surface-first 模式下，它不会再把
体积 beta 投射到表面。它优先使用两侧 Type-D；只要任一侧 Type-D 缺失，就与历史
`smooth_fs.py` 一样让两侧共同回退到 Type-B。输出文件名也保持历史下划线形式：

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
  --runs 01 02 03 04 \
  --freesurfer-subject sub05 \
  --slice-timing-file /cy/data/bids/tcustom_epi.txt
```

`--design` 可省略，之后再挂载设计。单独处理 `ses-02` 及以后 session 时，必须让
配置指向已经由 `ses-01/run-01` 建立的共享 `preproc/<subject>/reg_output`。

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

## 运行约束

- 严格复现原脚本时使用固定 `--slice-timing-file`；默认 BIDS timing 模式属于另一种科学参数选择。
- `ses-01/run-01` 是唯一允许创建 subject 级 bbregister 的输入。
- 原始 DICOM 只读；workdir 可能包含受限数据，不等同于匿名化。
- 不建议使用 `--stage all`；应按 QC 门逐段执行。
- 单 run 建议预留 64 GB RAM 和至少 20 GB 磁盘；batch 默认按 session 串行。

## 文档与开发

- [标准处理协议](STANDARD_PROCESSING_PROTOCOL.md)
- 查看全部参数：`fmri-agent <COMMAND> --help`

```bash
python -m pytest
ruff check fmri_pipeline tests
black --check fmri_pipeline tests
```

MIT License
