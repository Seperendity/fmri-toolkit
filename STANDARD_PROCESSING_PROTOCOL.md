# fMRI 标准处理协议（DICOM → BIDS → Surface GLM → Masked Beta）

本文档规定 `fmri-toolkit` 当前代码支持的标准处理流程。README 只提供项目入口和最短
命令路径；输入契约、科学参数、阶段语义、恢复规则、质量控制和输出要求以本文档为准。

文中的被试、采集时段和扫描序列分别对应 BIDS 的 `subject`、`session` 和 `run`。
“自动检查”表示代码会执行相应校验；“必须”和“不得”同时包括代码约束与本协议的操作
要求；“应由审核人员确认”表示程序不能代替科学判断。

## 1. 适用范围、流程边界与基本原则

当前流程面向一个被试及其一个或多个按采集时间排序的视觉任务 fMRI session，覆盖：

```text
DICOM 发现与批次规划
  → 人工审核与确认
  → BIDS 转换、验证和映射审计
  → 共享 T1、逐 session 场图和 FreeSurfer 准备
  → 跨 session 滚动功能预处理
  → 设计矩阵验证
  → fsaverage5 表面投影
  → 独立 session GLM 或统一 cross-session GLM
  → beta 平滑、拼接、筛选、掩膜和质量控制
```

普通执行器的阶段顺序为：

```text
discover → generate_config → validate_config → convert_bids
→ bids_validate → dicom_bids_audit → anat_fieldmap
→ freesurfer_prepare → preprocess_func → validate_design
→ project_func_surface → glmsingle → volume_to_surface
→ mask_betas → qc_report
```

`--stage` 表示执行到指定终点，并包含依赖链；它不表示只运行该阶段。推荐使用
`run-preprocess-sessions` 完成多 session 预处理，使用 `run-glm-sessions` 或
`run-glm-cross-session` 完成后续分析。`run-batch` 保留为逐 session 的通用兼容入口。

流程遵守以下原则：

- 一个 batch 只对应一个 BIDS 被试；身份、session 顺序、run 映射和 FreeSurfer 映射
  不得根据匿名目录名自行推测。
- `ses-01` 提供共享 T1 和 registration；场图、功能像、状态和质量控制仍按 session
  分别管理。
- 自动生成的配置、清单和计划必须先审核，再用于正式处理。
- 程序验证通过只说明输入和产物满足代码约束，不等于科学质量通过。
- 参考数据中的 run 数、volume 数和试次数不得直接作为新数据的默认值。

当前代码不会自动决定应排除哪些被试、run、试次或 condition，不会根据 FD、DVARS、
tSNR 等指标自动给出科学结论，也不执行 T1 去面部处理。执行器只支持本地运行，不负责
提交 Slurm 等集群作业。

## 2. 输入数据与采集约束

`plan-batch --data-root` 应指向同一被试全部采集 session 的共同父目录。固定辅助目录
`Session_design/` 不参与 session 发现，其他非隐藏一级子目录均被视为一次采集：

```text
<SUBJECT_SOURCE_DIR>/
├── <DICOM_SESSION_1>/
├── <DICOM_SESSION_2>/
├── ...
└── Session_design/
    ├── ses-01_design.npy
    └── ses-02_design.npy
```

原始 DICOM 应保持只读，`--workdir` 必须与源数据分离。规划器优先使用 DICOM 中的
`AcquisitionDateTime`，其次使用可组合的 acquisition、series 或 study 日期时间，最后
使用目录名中最后一个 `YYYYMMDD_HHMMSS`。时间必须能够解析且互不重复；按时间排序后
依次标记为 `ses-01`、`ses-02` 等。发现顺序错误时应修正输入并重新规划，不得手工重排
`batch.yaml`。

当前采集协议要求：

- `ses-01` 恰好包含一个 T1w，后续 session 不得包含 T1w。
- 每个 session 都包含 Siemens 双回波 GRE 场图所需的 `magnitude1`、`magnitude2` 和
  `phasediff`。
- 每个 session 至少包含一个任务 BOLD 序列。
- `ses-01/run-01` 必须在选中的 runs 中，用于生成被试级共享 registration。
- 每个被试必须提供明确的 FreeSurfer subject 映射；新规划默认复用已有 reconstruction。

发现代码把 `SeriesDescription` 转为小写后识别包含 `task` 的 MR 序列，而生成的
dcm2bids 配置使用 `SeriesDescription: TASK*`。因此标准输入应使任务序列说明以大写
`TASK` 开头；不满足时，发现与转换规则可能不一致，必须在批次清单中发现并修正。

BOLD 序列按 DICOM `SeriesNumber` 排序并映射为 `run-01`、`run-02` 等。DICOM/BIDS
审计覆盖完整 run 映射，包括未被选入后续分析的 BOLD；设计验证、GLM 和 beta 处理
只使用选中的 run。当前功能预处理只支持 `PhaseEncodingDirection` 为 `j` 或 `j-`、
Siemens phasediff 畸变校正以及 `dummy_scans: 0`。

## 3. 设计矩阵、试次与元数据契约

session design 可以在规划时提供，也可以在预处理后通过 `attach-design` 补充。推荐命名
为 `<SESSION>_design.npy`，解析器也接受下列形式，其中方括号表示可选的 `_design`：

```text
<SUBJECT>_<SESSION>[_design].npy
<SESSION>[_design].npy
session_XX[_design].npy
session-XX[_design].npy
XX[_design].npy
```

同一 session 找不到设计时保持 `pending`；匹配多个文件时失败。支持的数组形状为
`[runs, timepoints, conditions]` 或 `[1, runs, timepoints, conditions]`。也可以保存为
包含 `design` 的标量对象 `.npy`，并可同时提供 `condition_ids`。

设计必须满足：

- 数值有限且只能为 0 或 1，每个 TR 最多激活一个 condition。
- run 轴覆盖 DICOM 发现的全部 BOLD 序列，不只是选中的 run。
- `selected_run_indices` 固定等于 BIDS run 编号减 1，例如 `run-03 → 2`。
- 每个选中的 run 满足
  `functional volumes - drop_last_trs == design rows`，并共享一个非负
  `drop_last_trs`。
- `condition_ids` 如存在，必须与 condition 轴等长、非空且唯一。

规划和 `attach-design` 的自动推导还要求每个 design run 至少包含一个事件，且各 run
事件数一致；否则设计保持冲突状态。执行层本身支持逐 run trial 数：

```yaml
stimuli_per_run: 63          # 每个选中的 run 相同
stimuli_per_run: [63, 62]    # 与选中的 run 一一对应
stimuli_per_run: from_design # 执行时逐 run 计数
```

因此事件数不一致的实验需要人工审核配置，不能依赖规划器自动确认。配置值、设计实际事件
数和 GLMsingle beta trial 维度必须一致。`remove_every_n: null` 保留全部 trial；正整数
`N` 会在每个 run 内分别删除第 `N、2N、3N…` 个 trial，不跨 run 连续计数。

trial 顺序固定为 run 顺序后接各 run 内的 onset TR 顺序。独立 session GLM 使用过滤后的
试次数计算闭区间的 `start_stim_idx` 和 `end_stim_idx`；即使只请求后面的 session，
也会核对到最大请求 session 为止的完整 batch 前缀，使索引不受命令拆分方式影响。

BIDS `events.tsv` 使用 `onset = design row × TR`、`duration = glm.stimdur`，并把 trial
类型写为 `condition-NNNN`；当前不会把数据对象中的 `condition_ids` 写入 events 文件。

统一 cross-session GLM 使用单独的标量对象 `.npy`，必须包含：

```text
design, condition_ids, session_indicator, xvalscheme,
run_metadata, trial_metadata, tr, stimdur
```

可以附加 `excluded_trial_metadata`。`session_indicator` 必须是按时间连续、从 1 开始的
session 标签；`xvalscheme` 必须为每个 session 提供一个 leave-one-session-out fold；
run 和 trial metadata 必须与设计顺序一致。默认 `generic` profile 不固定数组形状和重复
次数，但要求至少两个 session、有限正数 TR/stimdur，并逐项核对 run metadata 与冻结的
batch。代码还提供两个 sub04 专用 profile，它们只适用于对应的已审核实验，不得作为
其他数据的默认规则。

## 4. 运行环境、配置与资源管理

项目要求 Python 3.9 或更高版本。完整流程还依赖 dcm2niix、dcm2bids、BIDS Validator、
FSL 和 FreeSurfer。代码要求 BIDS Validator 1.15.0：优先使用匹配版本的
`bids-validator`，否则调用 `npx --yes bids-validator@1.15.0`，后者可能需要网络。

发布与真实数据验收使用以下固定影像处理基线：dcm2bids 3.2.0、dcm2niix
v1.0.20250505、FSL 6.0.5 和 FreeSurfer 6.0.0。正式处理必须记录实际可执行文件路径
和软件版本，并与该基线逐项核对。其他版本即使能够运行，也不得直接视为与已验证
环境等价；使用前必须重新完成代表性真实数据验证和数值等价性检查。

仓库 CI 验证 Python 单元测试、包构建和安装入口，不安装或运行 DICOM、FSL、FreeSurfer
与真实 GLMsingle 工具链。软件版本发布前还必须按
[发布检查清单](RELEASE_CHECKLIST.md) 保存真实数据验证、人工 QC 和数值等价性证据。

规划器读取并固化以下工具路径：

```text
FSLDIR           默认 /usr/local/fsl
FREESURFER_HOME  默认 /usr/local/freesurfer
SUBJECTS_DIR     默认 /usr/local/freesurfer/subjects
```

运行时从配置重建工具环境；规划后修改 shell 变量不会改变已有 batch。迁移机器时应更新
配置并重新审核。

新规划使用的主要科学参数为：T1 BET fraction 0.5、WM threshold 0.5、GM threshold
0.4；默认从各 BOLD sidecar 读取 slice timing；输出体素为 2 mm 各向同性。默认
`surface_first` 模式固定使用 LH 后 RH、stimdur 3.0 秒、完整 Type-D 选项、
`fsaverage5`、4 mm beta 平滑、trilinear 投影、projection fraction 0.5、cortex only，
且 GLM 前不平滑功能像表面数据。

普通逐 session `preprocess_func` 使用 `preprocessing.max_parallel_runs`，默认 1，并且
不得超过 `execution.max_cpus`。推荐的滚动预处理队列改用 batch 级资源限制，代码默认值
如下：

```yaml
max_session_prepare_workers: 2
max_run_workers: 10
max_heavy_workers: 10
max_io_workers: 6
applywarp_memory_gb: 48.0
mri_convert_memory_gb: 24.0
memory_budget_gb: 600.0
memory_reserve_gb: 300.0
glm_session_workers: 2
max_attempts: 1
```

有效内存预算取配置预算与“系统或 cgroup 可用内存减 reserve”之间的较小值，并且必须
至少容纳一个最大任务的预留内存。`max_run_workers` 还受当前 CPU 亲和性限制。
这些参数只控制并发准入，不是操作系统级内存或 CPU 隔离；正式运行前必须根据机器和
其他负载调整。一个 subject workdir 同一时间只允许一个滚动预处理协调器。

## 5. 批次规划、审核与确认

设计已经准备好时，推荐使用：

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

设计尚未完成时省略 `--design-root`。`--runs 01 02 ...` 会把同一选择应用到每个
session；省略时分别使用各 session 发现的全部 BOLD。`--slice-timing-file` 只用于明确
复现经过审核的固定 fractional timing 文件。

规划只发现数据并写入：

```text
<SUBJECT_WORKDIR>/
├── batch.yaml
├── batch_manifest.tsv
└── ses-XX/
    ├── pipeline.yaml
    ├── run_manifest.json
    ├── dcm2bids_config.json
    └── dry_run.json
```

审核人员至少应核对：

1. 被试身份、session 时间和源目录一一对应。
2. `ses-01` 包含唯一 T1，后续 session 共享该 anatomy。
3. TASK 序列、`SeriesNumber` 和 run 编号映射正确。
4. TR、SliceTiming 项数、EffectiveEchoSpacing、相位编码方向和 DICOM 数量合理。
5. 双回波 EchoTime 与推导的 delta TE 正确。
6. 设计、试次规则、FreeSurfer 映射、输出路径和资源预算符合实验方案。

确认后执行：

```bash
fmri-agent confirm-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --reviewer <REVIEWER>
```

该命令只把 `needs_confirmation` 改为 `confirmed` 并记录审核人员；`missing` 和
`conflict` 不会被放行。设计 pending 时可以完成影像预处理，但不能进入
`validate_design` 及后续阶段。

## 6. BIDS 转换与影像预处理

推荐一次启动所有 session 的滚动预处理队列：

```bash
fmri-agent run-preprocess-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions all
```

`--sessions` 也接受 `01,02,03`。如果只请求后续 session，计划会自动加入仅作为依赖的
`ses-01`，并只运行其 `run-01` 以准备共享 registration。
`--skip-prepare` 要求转换、anatomy、FreeSurfer 和场图产物已经存在且可恢复；`--force`
只接受到 `freesurfer_prepare` 为止的准备阶段，已有冻结计划后不允许再 force 准备阶段。

准备阶段首先运行 dcm2bids、整理 BIDS 元数据、删除 `tmp_dcm2bids`，再执行正式 BIDS
Validator 和 DICOM/BIDS 映射审计。设计尚未提供时可以缺少 `events.tsv`，但 Validator
错误、映射不唯一、DICOM 数与 NIfTI volume 数不一致或关键元数据审计失败都会阻止
当前 session。`qc/bids_validation.json` 和 `qc/dicom_bids_audit.json` 必须为
`valid: true`。

共享 anatomy 固定由 `ses-01` 生成：`bet2 -f 0.5` 完成脑提取，FAST 使用
`-B -I 10 -l 10`，PVE2 和 PVE1 分别按 0.5 和 0.4 生成 WM/GM mask。每个 session
独立对 magnitude1 做脑提取和一次腐蚀，再使用本 session 的 delta TE 调用
`fsl_prepare_fieldmap SIEMENS`。下游任务只有在共享 T1 派生物和本 session 场图通过
文件存在性、图像形状、仿射及有限值检查后才会解锁。

FreeSurfer 默认 `mode: existing`，要求映射目录至少存在 `mri/brainmask.mgz`、
`surf/lh.white` 和 `surf/rh.white`。`recon_all` 模式会运行完整 `recon-all`，必须在规划
确认前审核资源和 subject 名称。

每个选中的 run 被拆成三个可恢复阶段：

```text
epi_ready:  slicetimer → mcflirt → epi_reg
applywarp:  applywarp --interp=spline
downsample: mri_convert → 配置的 2 mm 各向同性输出
```

TR、SliceTiming、EffectiveEchoSpacing 和 PhaseEncodingDirection 从对应 BOLD sidecar
读取。默认把 `SliceTiming / TR` 写入 fractional timing 文件；固定 timing 文件必须包含
已审核的 `[0,1)` 数值。预处理保留全部 volumes，`drop_last_trs` 只在设计验证和 GLM
输入阶段应用。

`ses-01/run-01` 在 `epi_ready` 后生成 native one-volume registration，在 downsample
后生成下采样 registration。其他 volume 预处理不依赖 registration，可以继续并行；
surface 投影必须等待完整 registration。调度器优先处理该关键 run，随后按 session 时间
顺序轮转并在 slot 释放时补充任务。

默认情况下，普通 run 失败不会阻止互不依赖的 session/run；其下游依赖会标记为
`blocked`，整体报告无效。`--fail-fast` 才会在首次失败后停止继续派发。最终产物会检查
四维 volume 数、有限值、运动参数、slice timing、registration 和必要输出是否完整。

## 7. 设计验证、表面投影、GLM 与 beta

设计在预处理后补充时执行：

```bash
fmri-agent attach-design \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --design-root <DESIGN_ROOT>

fmri-agent run-batch \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --sessions all \
  --from-stage bids_validate \
  --stage bids_validate \
  --force bids_validate
```

`attach-design` 会更新成功匹配的 session 配置，并在 BIDS 已存在时写入 events。缺失或
冲突会使命令返回非零，但成功关联的 session 会保留。重新运行 BIDS Validator 后，
`validate_design` 核对设计、功能 volume、trial 数和可选 condition IDs。

冻结的预处理计划包含配置标识。需要后补设计时，应先完成当前预处理任务；关联设计后，
不要再用已不匹配的旧计划继续滚动预处理。

默认 `surface_first` 使用下采样 registration，把每个 run 的 BOLD 以 trilinear、
projection fraction 0.5、cortex only 投影到左右 native surface，再转换到未平滑的
`fsaverage5`。GLM 输入前不平滑；single-trial beta 拟合后才进行 4 mm FWHM 平滑。

后续分析必须在以下两条路径中明确选择：

| 项目 | 独立 session GLM | 统一 cross-session GLM |
| --- | --- | --- |
| 模型范围 | 每个 session 一个模型 | 所有选中 session 共用一个模型 |
| 设计输入 | 各 session design | 独立审核的 global design |
| 交叉验证 | 各模型自己的 GLMsingle 设置 | leave-one-session-out |
| 模型输出 | 双半球共同选择 Type-D 或 Type-B | 只接受 Type-D |
| 主要用途 | 分 session beta 和稳定全局 offset | 统一 trial、condition 和 session 汇总 |

独立 session 路径执行：

```bash
fmri-agent run-glm-sessions \
  --batch <SUBJECT_WORKDIR>/batch.yaml \
  --subject sub-XX \
  --sessions 01,02,03
```

命令从 `validate_design` 执行到 `qc_report`，自动核对冻结 batch 中的 runs。session 之间
最多并行数默认取 `glm_session_workers: 2`；每个 session 内固定先 LH 后 RH。如果两侧
都有 Type-D，则共同使用 Type-D；任一侧缺 Type-D 时，两侧都必须存在 Type-B 才能共同
回退，否则失败。

统一 cross-session 路径先生成所有目标 session 的 surface BOLD：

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

该模式至少需要两个 session，要求所有 session 的 surface、mask、stimdur 和 GLM 设置
一致，并要求 global design 的 run metadata 与冻结 batch 精确一致。默认 `generic`
profile 只验证数据对象中的 TR 为有限正数，当前不会与 BOLD sidecar 的 TR 自动交叉核对，
因此必须人工确认。cross-session 模式固定先 LH 后 RH，只接受 Type-D。
自定义 `--output-root` 必须位于 batch workdir 内。

独立 session 的 beta 先按 LH/RH 拼接 vertices，再按 run 过滤 trial，最后应用同一半球
顺序的 surface mask，输出形状为 `(N_mask_vertices, N_retained_trials)`，并保存 session
metadata 和可选 condition IDs。cross-session 路径同时输出 global/session beta、
condition mean、condition/trial/run metadata、excluded trials 和 session offsets。已有
输出与本次计算不一致时不会被静默接受。

`volume_first` 仍作为兼容模式：先在 volume 中拟合 GLMsingle，再把 beta 投影到
surface。新规划默认 `surface_first`，两种模式不得在未审核的情况下混用。

## 8. 质量控制与人工验收

程序化 QC 覆盖 BIDS、DICOM 映射、T1/场图、功能预处理、设计、surface 投影、GLM、
beta 和最终输出。滚动预处理停在 `preprocess_func`，不会自动生成 HTML；应按 session
从已有产物构建报告：

```bash
fmri-agent build-qc-report \
  --config <SUBJECT_WORKDIR>/ses-01/pipeline.yaml
```

`--runs 01 02` 可以限制报告中的 runs。命令覆盖同一组 QC 报告，但不运行流水线阶段，
也不更新 state。

报告尽可能生成 T1 和组织 mask、FreeSurfer ribbon、场图、slice timing、motion、Power
FD、voxel shift、BOLD-to-T1、重采样、DVARS、global signal、carpet、tSNR 和 surface
tSNR。Power FD 使用 MCFLIRT 前三列旋转、后三列平移及 50 mm 头半径；0.5 mm 只是图中
参考线，不是自动排除阈值。缺少某些 reportlet 输入会产生 warning，不会自动判定科学
失败。

`qc_summary.valid` 只表示纳入报告的执行任务均已完成。代码固定写入
`visual_review_required: true` 和 `automatic_scientific_pass: null`，当前没有人工 QC
强制科学验收门槛或自动数据排除模型。审核人员至少应检查：

- BIDS 映射、volume 数、TR、slice timing、相位编码和场图 metadata。
- T1 脑提取、WM/GM mask、FreeSurfer ribbon、magnitude mask 和场图覆盖。
- 头动、畸变校正、EPI/T1 边界、registration、输出维度和 NaN/Inf。
- surface 覆盖和 tSNR、GLM 输入/输出形状、双半球模型选择、beta trial 顺序、mask 和
  condition metadata。

审核人员、审核时间、通过/失败和备注应在研究记录中保存。只有存在来源可信且协议相同
的历史结果时，才使用：

```bash
fmri-agent verify-reference \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --reference-preproc-root <READ_ONLY_REFERENCE_PREPROC_ROOT>
```

没有可信参考结果时，程序验证通过不能表述为“与历史结果逐字节一致”。

## 9. 状态恢复、输出管理与数据安全

每个 session 的 `state.sqlite` 保存 run/任务状态、阶段签名、输出路径及文件统计信息。
普通阶段签名组合实现、上游链、相关配置、外部输入和工具链；输出复用主要检查路径、大小
和 `mtime_ns`，不能宣称所有普通输出都经过内容 SHA-256。

普通执行可使用：

```bash
fmri-agent status --config <pipeline.yaml> [--run-id <RUN_ID>]
fmri-agent resume --config <pipeline.yaml> --stage <TARGET_STAGE> [--run-id <RUN_ID>]
```

不指定 `--from-stage` 时，执行器从 `discover` 开始检查并复用有效阶段。`--from-stage`
是包含指定阶段的执行边界，不是“从该阶段之后”；`--force <stage>` 重建指定阶段，并使
本次执行链中的后续阶段重新运行。force 只能用于已定位清楚的问题。

滚动预处理首次运行会写入冻结的 `batch_preprocess_plan.json`。计划记录输入、任务 DAG、
输出所有权、资源策略、实现和工具链标识；已有计划与当前输入或策略不一致时，在开始新
处理前拒绝执行。回执无效或产物损坏时，旧文件会改名为 `.invalid-*` 后重建。`failed`
任务只有在使用 `--retry-failed` 且 attempt 小于 `max_attempts` 时才会重试。

两种 batch GLM 使用版本化计划。分析选择改变时会归档旧计划并写入新计划，但不会自动
归档 cross-session 输出根；既有 `analysis_manifest.json` 与新分析标识不一致时，必须
改用新的 `--output-root`，或先人工归档旧输出。

主要输出结构为：

```text
<SUBJECT_WORKDIR>/
├── batch.yaml
├── batch_manifest.tsv
├── batch_preprocess_plan.json
├── batch_preprocess_report.json
├── batch_glm_sessions*.json
├── batch_glm_cross_session*.json
├── logs/batch_preprocess_telemetry.jsonl
├── preproc/<subject>/{reg_output,ses-XX/run-XX}
├── glm_cross_session/<subject>/
└── ses-XX/
    ├── pipeline.yaml
    ├── state.sqlite
    └── bids/{...}, glm/{...}, surface/{...}, masked_betas/{...}, logs/{...}, qc/{...}
```

应归档确认后的配置、清单、计划、解析后配置、实际软件版本、命令日志、状态、QC、
beta 和 metadata。workdir、DICOM、NIfTI、设计数组、状态库和日志可能包含受限数据或
原始路径，不得提交到 Git。BIDS metadata 整理只清除已知 sidecar 字段和临时转换目录，
不会对 T1 去面部，也不构成公开发布所需的完整匿名化；对外共享前必须在独立副本上执行
机构批准的去标识流程，并重新验证。

## 10. 执行检查清单与已知限制

新被试应按以下顺序处理：

1. 保持 DICOM 只读，将同一被试的全部 session 放入共同父目录。
2. 准备 session design；如需统一 GLM，另行生成并审核 global design。
3. 运行一次 `plan-batch`，核对 session 顺序、T1、场图、runs、设计和资源配置。
4. 执行 `confirm-batch`，保留审核人员和审核记录。
5. 使用 `run-preprocess-sessions --sessions all` 完成转换、anatomy 和功能预处理。
6. 为每个 session 生成并人工审核预处理 QC。
7. 设计后补时执行 `attach-design`，再重新运行 BIDS Validator 和设计验证。
8. 明确选择独立 session 或统一 cross-session GLM，不混用两类模型输出。
9. 核对 surface、GLM、beta、trial/condition metadata 和 stimulus offsets。
10. 归档配置、计划、环境、日志、状态、QC 和结果，不提交受限数据。

解释结果时必须考虑以下当前限制：

- T1 固定只在 `ses-01`，registration driver 固定为 `ses-01/run-01`。
- 自动关联 session design 要求各 run 事件数一致；逐 run 动态数量需要人工审核配置。
- `events.tsv` 不写数据对象中的真实 `condition_ids`。
- `surface_first` 固定使用 TR 1.5 秒的 single-session 输入检查、stimdur 3.0 秒、
  `fsaverage5`、4 mm、LH/RH 和完整 Type-D options。
- `generic` cross-session GLM 不自动把 global design TR 与 BOLD sidecar TR 交叉核对。
- cross-session GLM 只接受 Type-D，没有 Type-B 回退。
- global design 必须在仓库外生成并由研究人员审核。
- 预处理只支持 Siemens phasediff、`dummy_scans: 0` 和 `j`/`j-` 相位编码。
- 自动 QC 没有强制科学验收门槛，也不保存结构化的人工通过/失败状态。
- 普通阶段复用不是所有输出的全内容哈希；冻结预处理计划不能原地增加 session 或修改
  资源策略。
- 当前执行器只支持本地运行，资源准入不是容器或调度系统的硬隔离。

这些限制属于发布说明的一部分；任何版本候选都必须在
[发布检查清单](RELEASE_CHECKLIST.md) 中记录接受、缓解或修复结论。
