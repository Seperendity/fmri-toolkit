# fMRI Toolkit

<p align="right">
  <a href="README.md">English</a> | <strong>简体中文</strong>
</p>

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)
[![FreeSurfer](https://img.shields.io/badge/FreeSurfer-6.0.0-green.svg)](https://surfer.nmr.mgh.harvard.edu/)
[![FSL](https://img.shields.io/badge/FSL-6.0.5-orange.svg)](https://fsl.fmrib.ox.ac.uk/fsl/)

本工具提供了一个高度可配置的 fMRI 数据处理框架，专为多会话 (Multi-session)
视觉任务设计。系统构建了端到端的自动化工作流：以原始 DICOM 与校验后的设计矩阵为
输入，无缝衔接 BIDS 转换、解剖预处理、跨序列调度、Surface GLM、单试次
(Single-trial) 激活估计与全链路质量控制。为应对大规模神经影像计算的挑战，框架内置
计划冻结、状态管理、I/O 记录与结构化日志，具备极高的系统鲁棒性，实现了可靠的断点
恢复与全流程数据溯源。

> 当前版本为研究软件。命令成功和程序化验证通过不等于科学质量审核通过；配准、运动、
> 设计矩阵、surface 和 beta 仍需人工检查。

当前包元数据为 **0.1.0 Alpha**，尚未创建正式版本标签。CI、真实数据验收和发布操作的
边界与必需证据见 [发布检查清单](RELEASE_CHECKLIST.md)。

## 核心优势

- **配置驱动**：数据选择、科学参数、资源和输出路径集中保存在可审核配置中。
- **多 session 编排**：按采集时间排序 session，共享 T1、FreeSurfer 和 registration。
- **动态 run 队列**：在 subject 范围内滚动补充任务，并分别约束重型计算、I/O 和内存。
- **两种 GLM 范围**：支持独立 session 模型和统一 cross-session Type-D 模型。
- **可恢复执行**：状态、冻结或版本化计划、任务回执和输出检查共同控制复用。
- **分阶段 QC**：覆盖 BIDS、预处理、设计、surface、GLM 和 beta，同时明确人工审核边界。
- **可追溯输出**：保留 resolved config、命令、版本指纹、报告和 trial/condition metadata。

## 核心处理流程

```text
DICOM sessions
  -> 发现、配置、人工确认
  -> BIDS 转换、正式验证与 DICOM/BIDS 审计
  -> ses-01 T1 + 每 session 场图 + FreeSurfer
  -> subject 级滚动队列：epi_ready -> applywarp -> downsample
  -> 预处理视觉 QC
  -> 设计、run 与 TR 校验
  -> 未平滑 BOLD 投影到 LH/RH fsaverage5
       |-> 独立 session GLM -> LH/RH 独立拟合并共同选择模型类型 -> 4 mm beta 平滑 -> masked beta + QC
       `-> 统一 cross-session Type-D GLM -> 4 mm beta 平滑 -> global/session beta
```

公共 stage DAG、队列内部 phase、依赖和两种 GLM 的差异见
[标准处理协议](STANDARD_PROCESSING_PROTOCOL.md)。

## 安装

建议使用独立 Python 环境：

```bash
python -m pip install -e '.[glm]'
fmri-agent --help
```

完整流程还需要 dcm2niix、dcm2bids、BIDS Validator、FSL 和 FreeSurfer；当前已验证的
影像处理环境使用 **FSL 6.0.5** 和 **FreeSurfer 6.0.0**。
精确的运行时约束、环境变量、版本记录和工具路径规则见
[运行环境、配置与资源管理](STANDARD_PROCESSING_PROTOCOL.md#4-运行环境配置与资源管理)。

## 快速开始

下面是设计矩阵已经准备好时的推荐 multi-session 路径。尖括号内容需替换为实际值；
输入布局、设计命名和延后关联设计见协议。

### 1. 规划 batch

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

`plan-batch` 必须提供 `--data-root`、`--workdir`、`--subject` 和
`--freesurfer-subject`，分别表示同一被试全部采集 session 的共同父目录、该被试的处理
输出目录、BIDS 被试标签和 `SUBJECTS_DIR` 下的 FreeSurfer 重建目录名（例如
`sub04_recon`）。当前默认配置使用已有 FreeSurfer 重建；执行器在启动任务前会检查这个
映射，并在后续配准和表面投影中使用它，因此不能省略。`--dataset-id` 和可重复使用的
`--author` 用于 BIDS 数据集元数据；其余参数按数据与实验设计需要提供，详见协议。

如果 `ses-01` 没有 T1w DICOM 序列，可增加以下参数复用已经确认的 T1w：

```bash
  --external-t1 /path/to/sub-XX_ses-01_T1w.nii.gz
```

必须同时存在对应的 JSON sidecar。规划阶段会完整读取 NIfTI 体素，将图像和经过
隐私脱敏的 sidecar 复制到隔离的 `ses-01` BIDS 目录，分别记录源文件与 staged
文件哈希，并要求确认 participant 身份。`ses-01` 已有 T1w 序列时不要传入该参数；
同时提供 DICOM T1w 和 `--external-t1` 会直接报错。

该命令只发现数据、推导参数并生成计划，不执行影像处理：

- `batch.yaml`：后续所有 batch 命令的被试级入口和调度依据。`confirm-batch`、
  `run-preprocess-sessions` 及后续 batch GLM 命令通过 `--batch` 读取它，以确定按采集
  时间排列的 session、共享 anatomy 依赖、各 session 的 `pipeline.yaml` 路径、batch
  资源设置和审核状态。
- `batch_manifest.tsv`：上述 session 映射的表格版清单，便于人工核对采集时间、run、T1、
  design 和配置路径。
- `ses-XX/pipeline.yaml`：单个 session 的完整可执行配置，固化输入、输出、DICOM 映射、
  预处理、FreeSurfer、GLM、资源和参数审核状态；后续命令实际按这些配置运行。
- `ses-XX/run_manifest.json`：从已发现 DICOM 序列到 BIDS run 标签的必需冻结映射。
  后续命令只校验该文件，不会自动重建。

预检会把每个 config 和配套 manifest 与 batch 的 participant、session、run 选择、
源目录及工作目录逐项绑定。

应把 `plan-batch` 生成的整个工作目录视为不可拆分的执行计划；不要只复制或手工创建
`batch.yaml` 或单独的 `pipeline.yaml`。

### 2. 审核并确认

检查 session 顺序、subject 身份、T1、场图、run 映射、设计、FreeSurfer 映射和资源
配置，然后记录 reviewer：

```bash
fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>
```

### 3. 运行跨 session 预处理队列

```bash
fmri-agent run-preprocess-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions 01,02,03
```

`--sessions` 接受逗号分隔的 session 编号，例如 `01,03,05`；使用 `all` 或省略该
参数时处理 batch 中的全部 session。如果只选择后续 session，队列会自动加入
`ses-01` 作为依赖，但只运行其 `run-01` 来准备共享 anatomy 和 registration，不会把
`ses-01` 的其他 run 当作本次请求处理。首次运行选择的 session 会写入冻结的
`batch_preprocess_plan.json`；中断后恢复应使用相同的选择和资源设置。

该命令是完整的 multi-session 影像预处理入口：它自动执行或恢复 BIDS 转换与验证、
共享 anatomy、FreeSurfer 检查、各 session 场图处理，以及选中 BOLD runs 的功能像
预处理，终点为 `preprocess_func`。命令成功后，所选 session 的 fMRI 影像预处理即完成。

执行中断时直接重跑同一条 `run-preprocess-sessions` 命令即可复用已完成任务。资源默认值、覆盖参数和
更详细的恢复规则见协议。

### 4. 查看预处理 QC

对每个待审核 session 从已有输出生成自包含 HTML，例如：

```bash
fmri-agent build-qc-report \
  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
```

打开 `<SUBJECT_WORKDIR>/ses-01/qc/qc_report.html`，完成运动、畸变、配准、时序和覆盖的
人工审核；其余 session 使用对应配置重复执行。

### 5. 自动 QC 判读（可选）

生成视觉报告后，`qc-judge` 会定量筛查每个 run（FD、standardized DVARS、session 内
robust-z 异常），并可选地让视觉模型判读渲染出的 reportlet。单 session 模式：

```bash
fmri-agent qc-judge  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
fmri-agent qc-review --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
fmri-agent qc-label  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml \
  --run 09 --label pass --reviewer YOUR_NAME
```

batch 模式一次判读整个被试：每个 session 使用自己的 pipeline 配置（含各自的
`qc_judge` 阈值与视觉设置），尚未生成视觉报告的 session 记为 `skipped` 而不是失败；
汇总报告 `batch_qc_judge.json` 和跨 session 分诊页 `batch_qc_dashboard.html`
写在 `batch.yaml` 旁边，dashboard 中每个 session 名会链接到对应的人工复核页：

```bash
fmri-agent qc-judge --batch <SUBJECT_WORKDIR>/batch.yaml \
  [--sessions 01,02] [--skip-visual] [--force]
```

人工标注支持逗号分隔的批量形式——同一个判定一次写入多个 run 的记录
（任一 run 缺少记录时整体不写入）：

```bash
fmri-agent qc-label --config ... --runs 02,04,05 --label pass \
  --reviewer YOUR_NAME
```

视觉 judge 在 session YAML 的 `qc_judge.visual` 下配置：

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

- `vllm`（默认）：任意 OpenAI-compatible 端点（`base_url`、`model`，可选
  `api_key_file`），面向自部署 VLM（如 Qwen）。
- `deepseek`：DeepSeek 官方 API；设置环境变量 `DEEPSEEK_API_KEY` 并使用
  `model: deepseek-v4-flash-vision-exp`——目前唯一接受图像输入的 DeepSeek 模型，
  上游标记为 experimental。
- `codex`：调用本地已安装且已登录的 Codex CLI（`codex login`），可直接使用
  ChatGPT/Codex 订阅额度而无需 API key；仅当需要固定模型时才设置 `model:`。

BOLD–T1 可选用已完成小样本检查的对应切面模式：在 `qc_judge.visual` 下设置
`registration_view: paired`、`enable_thinking: true`、`max_tokens: 8192`
（推理开关仅支持 `provider: vllm`）。先重新生成 QC 报告，产生
`run-XX-bold-to-t1-paired.png`；缺少该图时不会退回旧拼图。默认仍为
`mosaic`、关闭推理、512 输出 token。上述设置参与缓存身份，实际配对图与判据
均冻结供复核；输出截断记为 ERROR。该视图只检查三个对应切面，尚未验证对全部
局部配准缺陷的覆盖，实测结果和限制见试验计划。

QC 报告还包含独立的配准信号支持检查：统计固定白质位于 BOLD 信号支持区之外的比例和距离，
并生成带全局上下文的异常 ROI 图。它会校验毫米单位与物理网格；信号脱落也可导致异常，
因此默认只提供描述性证据。开发集拟合的复核阈值和与 VLM 的组合规则目前仅在隔离试验中使用，
未接入正式自动放行；见[QC 试验计划](docs/development/qc-uncertainty-v1-plan.md)。

agent 只负责筛查：FAIL/REVIEW 必须通过 `qc-label` 由人工确认，所有记录保留 reviewer
provenance，供后续一致性分析导出（`fmri-agent qc-export`）。

需要独立标注配准质量时，使用 `qc-review --config ... --blind --checkpoint bold_to_t1`。
页面展示全部案例的冻结证据，不包含模型结论；按页面附带的证据 ID 进行检查点标注，
并通过 `qc-export --config ... --format annotations` 导出多专家原始事件。
具体命令和当前实现边界见[QC 试验计划](docs/development/qc-uncertainty-v1-plan.md#7-当前可用功能与试用方法)。

### 6. 选择 GLM 范围

独立 session 模型：每个 session 分别拟合，batch 前缀仅用于稳定 stimulus offset。

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-XX \
  --sessions 01,02,03
```

统一 cross-session 模型：先为全部目标 session 生成 surface BOLD，再使用已审核的
global design 拟合一个严格 Type-D 模型。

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

global design payload、profile、Type-D 限制和 cross-session 输出契约见协议。

## 输出概览

| 类别 | 主要内容 |
|---|---|
| 规划与审计 | batch/session 配置、manifest、冻结或版本化计划、resolved config |
| BIDS | 转换后的 session 数据、events 和 validator/audit 报告 |
| 预处理 | 共享 anatomy/registration、逐 run NIfTI、phase 回执和调度遥测 |
| Surface 与 GLM | LH/RH functional surface、GLMsingle 模型、平滑前后 beta |
| Beta 与 metadata | session beta、global beta、condition 汇总、trial 和 offset metadata |
| QC 与状态 | SQLite 状态、命令 JSONL、结构化 QC、自包含 HTML 和 batch 报告 |

输出只会在对应模式执行后出现；完整目录、文件名、shape 和语义见
[状态恢复、输出管理与数据安全](STANDARD_PROCESSING_PROTOCOL.md#9-状态恢复输出管理与数据安全)。

## 文档入口

[STANDARD_PROCESSING_PROTOCOL.md](STANDARD_PROCESSING_PROTOCOL.md) 是详细且可执行的
规范，统一维护以下内容：

- 数据、采集协议、输入命名和配置字段。
- stage、队列、资源、共享 registration 和失败行为。
- session/global design、trial、condition ID 和 offset。
- surface、两种 GLM、fallback、beta、mask 和 metadata。
- QC、人工审核、状态、fingerprint、恢复、输出和已知限制。

其他发布和实现文档：

- [CHANGELOG](CHANGELOG.md)：当前候选相对旧版仓库的重要变化。
- [RELEASE_CHECKLIST](RELEASE_CHECKLIST.md)：代码门禁、科学验证、隐私和发布步骤。
- [Cross-session dynamic queue implementation notes](docs/development/cross-session-dynamic-queue.md)：
  队列架构、确认过的决策、测试矩阵和仍待完成的 benchmark。

查看当前 CLI 参数：

```bash
fmri-agent <COMMAND> --help
```

## 开发与问题报告

安装开发依赖并运行测试：

```bash
python -m pip install -e '.[glm,dev]'
python -m ruff check .
python -m pytest
```

GitHub Actions 对 `main`、`dev`、相关 pull request 和 `v*` 标签运行相同的基础门禁，并
额外验证 Python 3.9/3.12/3.14、sdist/wheel、Twine metadata 和安装后的 CLI。
`main` 要求汇总检查 `Release gate` 成功；完整发布仍必须执行
[发布检查清单](RELEASE_CHECKLIST.md)。

提交问题时请提供去标识化后的配置、实际工具版本、run ID、相关 QC JSON 和最后一条
命令日志。不要上传 DICOM、NIfTI、设计数组、受限路径或其他参与者数据。

## 许可证

本项目采用 [MIT License](LICENSE)。
