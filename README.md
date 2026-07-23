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
    dicom["DICOM"] --> bids["BIDS 转换"]
    bids --> bids_qc{"BIDS 验证与审计"}
    bids_qc --> anat["T1 / 场图预处理"]
    anat --> func["功能预处理<br/>时序、运动、畸变校正与 2 mm 重采样"]
    func --> design_qc{"设计验证<br/>run、TR 与设计行对齐"}
    design_qc --> glm["GLMsingle<br/>体积空间 beta"]
    glm --> native["native surface"]
    native --> fsaverage["fsaverage5"]
    fsaverage --> smooth["4 mm FWHM smoothing"]
    smooth --> mask["ROI mask 与 trial 筛选"]
    mask --> output["masked beta 与 metadata"]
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

`validate_design` 是进入 GLM 的 QC 门。需要先确认各 run 的功能像时间点数减去
`drop_last_trs` 后与设计矩阵行数一致，再运行计算量较大的 GLMsingle。

#### 只运行 GLMsingle

逐阶段验证或只需要体积空间 beta 时，先单独完成 `validate_design`，再执行：

```bash
fmri-agent resume \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --from-stage glmsingle \
  --stage glmsingle \
  --run-id <PIPELINE_RUN_ID>
```

该命令只执行 `glmsingle`，不会重做预处理，也不会继续执行
`volume_to_surface` 或 `mask_betas`。`fmri-agent` 等价于
`python -m fmri_pipeline.cli`。

命令行关键参数：

| 参数 | 作用 |
|---|---|
| `--config` | 当前 session 的已确认 `pipeline.yaml` |
| `--from-stage glmsingle` | 从 GLMsingle 开始，不重新调度已经通过的设计验证和预处理 |
| `--stage glmsingle` | 以 GLMsingle 为终点，阻止流程自动进入表面投射 |
| `--run-id` | 将 GLM 任务记录到已有 pipeline run；不是影像的 `run-XX` |
| `--auto-runs` | 可选，从已有 `run-XX/f_downsampled.nii.gz` 自动选择 run；受控复现时通常使用 YAML 中明确确认的 run，不添加此参数 |
| `--force glmsingle` | 强制重算 GLMsingle；常规首次运行或续跑不要添加 |

GLMsingle 使用的主要科学参数位于 `pipeline.yaml`：

| 配置 | 作用 |
|---|---|
| `glm.design.path` | session 设计矩阵 `.npy` |
| `glm.design.selected_run_indices` | BIDS run 到设计矩阵 run 轴的映射 |
| `glm.drop_last_trs` | 从每个功能 run 末尾移除、但不进入 GLM 的 TR 数 |
| `glm.stimdur` | 每个刺激事件的持续时间，单位为秒 |
| `glm.options.wantlibrary` | 启用候选 HRF library |
| `glm.options.wantglmdenoise` | 启用 GLMdenoise |
| `glm.options.wantfracridge` | 启用 fractional ridge regression |

TR 从每个 BOLD sidecar 的 `RepetitionTime` 读取；所选 run 必须具有相同 TR。
运行前还会检查所有功能像的空间形状、affine、有限值和设计对齐。完成后查看：

```text
<SESSION_WORKDIR>/qc/glm_input_validation.json
<SESSION_WORKDIR>/qc/glm_execution.json
<GLM_DIR>/<SUBJECT>/<SESSION>/TYPED_FITHRF_GLMDENOISE_RR.npy
```

`TYPED_FITHRF_GLMDENOISE_RR.npy` 中 `betasmd` 的形状为
`(X, Y, Z, N_trials)`。例如 `(90, 108, 128, 420)` 表示：

| 维度 | 含义 |
|---|---|
| `90` | 2 mm 体积空间 X 方向的体素数 |
| `108` | 2 mm 体积空间 Y 方向的体素数 |
| `128` | 2 mm 体积空间 Z 方向的体素数 |
| `420` | 按 run 顺序拼接的单 trial beta 数；例如 4 个 run × 每 run 105 个 trial |

第四维不是时间点数，也不是设计矩阵条件列数。GLMsingle 为每次 trial 单独估计
一张三维 beta 图；同一条件重复出现时仍产生多个 beta，因此 416 个条件列可以对应
420 个 trial beta。

#### 运行完整 GLM 到 masked beta

多个 session：

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-03 \
  --sessions 07,09,10,14,22,23,29,36,41
```

`--sessions` 使用逗号分隔。命令自动发现每个 session 已完成的 run，并依次执行
`validate_design -> glmsingle -> volume_to_surface -> mask_betas`。metadata 的
`start_stim_idx/end_stim_idx` 在本次指定的 session 集合内连续累计。

单个 session：

```bash
fmri-agent run \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --from-stage validate_design \
  --stage mask_betas \
  --auto-runs
```

`--auto-runs` 从 `<preproc_dir>/<subject>/<session>/run-XX/f_downsampled.nii.gz`
发现已完成 run，并同步校验 BIDS sidecar 与设计矩阵。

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
