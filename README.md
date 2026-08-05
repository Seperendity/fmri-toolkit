# fMRI Toolkit

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)

面向多 session 视觉任务 fMRI 的配置驱动处理工具。从 DICOM 和人工审核后的设计开始，
统一管理 BIDS 转换、共享解剖处理、跨 session run 调度、surface GLM、single-trial
beta 和 QC；通过冻结计划、状态库、输入输出记录和结构化日志提供断点恢复与可追溯性。

> 当前版本为研究软件。命令成功和程序化验证通过不等于科学质量审核通过；配准、运动、
> 设计矩阵、surface 和 beta 仍需人工检查。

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
影像处理环境使用 **FSL 6.0.5** 和 **FreeSurfer 6.0.0**（代码不强制锁定这两个版本）。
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

该命令只发现数据、推导参数并生成 `batch.yaml`、`batch_manifest.tsv` 和各 session 的
`pipeline.yaml`，不执行影像处理。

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
  --sessions all
```

队列在同一 subject 的全部 session 中滚动调度 runs，并让 `ses-01/run-01` 优先准备
共享 registration。资源默认值、覆盖参数和恢复规则见协议。

### 4. 查看预处理 QC

对每个待审核 session 从已有输出生成自包含 HTML，例如：

```bash
fmri-agent build-qc-report \
  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
```

打开 `<SUBJECT_WORKDIR>/ses-01/qc/qc_report.html`，完成运动、畸变、配准、时序和覆盖的
人工审核；其余 session 使用对应配置重复执行。

### 5. 选择 GLM 范围

两条路径是不同分析，不应把输出混作同一模型。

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

查看当前 CLI 参数：

```bash
fmri-agent <COMMAND> --help
```

## 开发与问题报告

安装开发依赖并运行测试：

```bash
python -m pip install -e '.[glm,dev]'
python -m pytest
```

提交问题时请提供去标识化后的配置、实际工具版本、run ID、相关 QC JSON 和最后一条
命令日志。不要上传 DICOM、NIfTI、设计数组、受限路径或其他参与者数据。

## 许可证

本项目采用 [MIT License](LICENSE)。
