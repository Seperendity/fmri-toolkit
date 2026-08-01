# fMRI 标准处理协议（DICOM → BIDS → 预处理）

版本：1.2  
适用范围：同一视觉任务范式的新被试、多 session 动态 run 处理  
终止阶段：`validate_design`；不包含 GLM、表面映射、平滑或 beta 提取

## 1. 核心原则

一个 subject 可由一次批量规划生成多个 session，但每个 session 始终保留独立的
`pipeline.yaml`、workdir、状态库、命令日志和 QC。批次默认串行执行，避免多个
高内存 `applywarp` 同时运行。

流程不得静默猜测身份、session 顺序、run 映射或科学参数。自动发现的结果必须写入
机器可读清单；身份、采集顺序、run 顺序、共享 T1 和刺激时长由 reviewer 确认。

设计矩阵不是 DICOM→BIDS 和功能预处理的前置条件。无设计时可运行到
`preprocess_func`；`validate_design` 及更后阶段必须等待设计补齐。

## 2. 输入布局与契约

### 2.1 批次目录

`--data-root` 必须是某个被试全部采集 session 的父目录，其每个非隐藏一级子目录
代表一次采集：

```text
DATA_ROOT/
├── SCAN_20250606_145246_163000/
├── SCAN_20250613_101530_120000/
└── ...
```

规划器按以下优先级确定 session 时间：

1. DICOM sidecar 的 `AcquisitionDateTime`。
2. DICOM 的 acquisition/series/study date 与 time 组合。
3. 目录名中的 `YYYYMMDD_HHMMSS`。

时间必须存在、唯一且严格递增。最早为 `ses-01`，之后依次编号。不要手工重排
`batch.yaml`；发现顺序错误时应修正输入后重新运行 `plan-batch`。

### 2.2 每个 session 的影像

每个 session 至少需要：

- 一个或多个 TASK BOLD series。
- Siemens 双回波 GRE 场图：magnitude1、magnitude2、phasediff。
- 明确的 DICOM source directory 和可核对的 series metadata。

当前研究协议要求且仅允许 `ses-01` 含一个 T1w。规划器会验证时间最早的 session
恰有一个 T1w、后续 session 均无 T1w，并固定 `anatomy_session: ses-01`；违反时立即
停止。`ses-01` 执行 T1 BET/FAST，后续 session 复用它的 T1 和结构像派生物，但场图
与功能数据仍按 session 独立处理。

每个被试还需提供可用于 bbregister 的既有 FreeSurfer subject 映射。不得根据匿名
目录名自行推断被试身份。

### 2.3 设计矩阵

设计可在规划时提供，也可后补。支持形状：

- `[1, runs, timepoints, conditions]`
- `[runs, timepoints, conditions]`

当前范式检查：

- 值必须为 0/1，且每个 TR 最多一个 active condition。
- 每个 run 的事件数由当前范式设计矩阵推导，允许同一 session 内不同 run 数量不同。
  `beta_extraction.stimuli_per_run` 可写统一正整数、逐-run 正整数列表或
  `from_design`。
- 标准化 object payload 可以包含与 design condition 轴一一对应且唯一的
  `condition_ids`；最终 mask 输出需保存与 beta trial 列对齐的 condition ID。
- `selected_run_indices` 固定为 BIDS run 编号减 1，例如 runs=`01 03` 对应
  `[0, 2]`。
- `drop_last_trs = BOLD volumes - design rows`，各 run 必须可由同一个非负整数表达。
- 刺激时长为 3.0 秒，必须由 reviewer 确认。

参考样本的 6 runs、334 volumes、332 design rows 和 `drop_last_trs=2` 只是实例，
不得作为新数据的固定值。

## 3. 固定环境与资源

参考环境：

- Python 3.9+
- dcm2bids 3.2.0
- dcm2niix v1.0.20250505
- FSL 6.0.5
- FreeSurfer 6.0.0
- BIDS Validator 1.15.0

规划器在生成 session 配置时读取 `FSLDIR`、`FREESURFER_HOME` 和
`SUBJECTS_DIR`；未设置时使用历史默认路径。`conversion.command` 默认由 PATH 解析的
`dcm2bids`，工具根目录则固化在配置中：

```yaml
conversion:
  command: dcm2bids

execution:
  fsl_dir: /usr/local/fsl
  freesurfer_home: /usr/local/freesurfer

freesurfer:
  subjects_dir: /usr/local/freesurfer/subjects
```

每次执行都从 resolved config 构造 `FSLDIR`、`FREESURFER_HOME`、`SUBJECTS_DIR` 和
对应 PATH 前缀。规划完成后再修改 shell 中的同名环境变量，不会静默改变该 batch 的
工具根目录；需要迁移环境时应先修改并重新审核配置。

单 run 建议 64 GB RAM 和至少 20 GB 可用磁盘。`max_memory_gb` 是资源声明，
不替代调度器或容器限制。功能预处理通过 `preprocessing.max_parallel_runs` 启用有界
run 级并发，默认值为 `1`，并且不得超过 `execution.max_cpus`。不要恢复旧脚本固定
并发 10 个 run 的无条件策略；应根据 CPU、RAM 和存储 I/O 显式设置上限。

## 4. 批量规划与人工确认

```bash
fmri-agent plan-batch \
  --data-root <SUBJECT_SESSION_PARENT> \
  --workdir workdirs/<SUBJECT> \
  --subject sub-XX \
  --dataset-id <DATASET_ID> \
  --author "<AUTHOR>" \
  --freesurfer-subject <FREESURFER_SUBJECT>
```

可选参数：

- `--design-root <DIR>`：规划时自动匹配已有设计。
- `--runs 01 02 ...`：显式选择每个 session 都存在的 runs；省略时逐 session
  使用检测到的全部 BOLD series。
- `--anatomy-session ses-01`：可显式声明固定协议；其他 session 值会被拒绝。

规划器为每个 session 生成：

```text
pipeline.yaml
run_manifest.json
dcm2bids_config.json
dry_run.json
```

批次根目录生成 `batch.yaml` 和 `batch_manifest.tsv`。人工核对：

- session 时间和源目录是否一一对应。
- `ses-01` 是否为预期的首次采集并含唯一 T1。
- 每个 TASK series 是否按 `SeriesNumber` 对应正确 run。
- runs 是否升序、两位编号且无重复。
- TR、SliceTiming 项数、EffectiveEchoSpacing、相位编码方向和每 run DICOM 数量。
- 双回波 EchoTime 与自动计算的 delta TE。
- FreeSurfer 被试映射、Authors 和刺激时长。
- 后续 session 的 `anatomy_source_session` 是否指向 `ses-01`。

确认后执行：

```bash
fmri-agent confirm-batch \
  --batch workdirs/<SUBJECT>/batch.yaml \
  --reviewer "<REVIEWER>"
```

`confirm-batch` 会把各配置中的 `needs_confirmation` 标为 `confirmed`。`missing`
或 `conflict` 不会被自动放行，必须先修复输入或配置。

## 5. 无设计时的执行顺序

### 5.1 DICOM → BIDS 与审计

```bash
fmri-agent run-batch \
  --batch workdirs/<SUBJECT>/batch.yaml \
  --stage dicom_bids_audit
```

自动执行：

- dcm2bids 转换和 BIDS metadata finalization。
- 清理最终 sidecar 中已知身份/准识别字段。
- 删除 `tmp_dcm2bids` 临时树。
- 运行官方 BIDS Validator 1.15.0。
- 对全部检测到的 TASK runs 核对 DICOM 文件数、NIfTI volumes、SeriesNumber、
  SeriesDescription、ProtocolName、TR、SliceTiming 项数、EffectiveEchoSpacing 和
  PhaseEncodingDirection。

设计 pending 时不生成 `events.tsv`。Validator 可保留缺少 events 的提示，但任何
error 或内部映射审计失败都会停止该 session。接受门：

- Validator errors=0。
- run→series 映射唯一且完整。
- 每个 run 的 DICOM 文件数等于 NIfTI volumes。
- session 内关键采集参数符合审计规则。
- `qc/bids_validation.json` 与 `qc/dicom_bids_audit.json` 均为 `valid: true`。

### 5.2 T1 与场图

```bash
fmri-agent run-batch \
  --batch workdirs/<SUBJECT>/batch.yaml \
  --stage anat_fieldmap
```

`ses-01` anatomy 固定步骤：

1. T1 BET：`bet2 -f 0.5`。
2. FAST：`fast -B -I 10 -l 10`。
3. WM：PVE2 threshold=0.5 后二值化。
4. GM：PVE1 threshold=0.4 后二值化。

每个 session 独立步骤：

1. magnitude1 BET：fraction=0.5。
2. 腐蚀一次 magnitude brain mask。
3. `fsl_prepare_fieldmap SIEMENS`，delta TE 来自该 session 双回波 JSON。

后续 session 的共享结构像配置必须同时记录 `source_session`、T1 路径和结构像
预处理目录。运行时要求这些共享产物真实存在；缺失时停止，不会在无 T1 的 session
中猜测替代文件。

人工 QC：T1 脑提取、WM/GM mask、magnitude mask、场图有限值与覆盖范围。每个
session 的场图都必须单独检查。

### 5.3 功能预处理

```bash
fmri-agent run-batch \
  --batch workdirs/<SUBJECT>/batch.yaml \
  --stage preprocess_func
```

每个选中 run 执行：

1. TR 始终从各 run 的 BOLD JSON 读取。默认从同一 JSON 读取 `SliceTiming`；
   原脚本复现必须在规划时传入 `--slice-timing-file <TCUSTOM_FILE>`。
2. `slicetimer` 使用已校验的逐 run timing 或固定 tcustom。
3. `mcflirt`：cost=normmi、meanvol、plots。
4. `epi_reg`：使用该 session 的场图、相位编码信息和共享/本 session T1。
5. `applywarp`：spline 插值到 0.8 mm T1 空间。
6. `mri_convert`：降采样到 2 mm 各向同性。
7. 仅 `ses-01/run-01` 生成 subject 共享的两套 bbregister 文件，保存到
   `<preproc_dir>/<subject>/reg_output`；后续 run/session 只读复用，缺失时失败。

不同 run 可由最多 `preprocessing.max_parallel_runs` 个 worker 并发执行，单个 run 内的
上述命令顺序不变。每个 worker 使用独立命令日志且不写 SQLite；主线程等待全部 worker，
检查所有核心产物和共享 registration 后再统一完成 `preprocess_func` 状态。后续 session
已有 subject 级 registration，因此不会再次执行 bbregister。

预处理 NIfTI 保留全部 volumes；此时不需要 `drop_last_trs`。人工 QC 至少包括
motion、EPI/结构像边界、畸变校正、bbregister overlay、输出维度和 NaN/Inf。

## 6. 后补设计并完成验收

设计目录支持以下文件名，其中编号按 session 替换：

```text
sub-XX_ses-01.npy
ses-01.npy
session_01.npy
session-01.npy
01.npy
```

执行：

```bash
fmri-agent attach-design \
  --batch workdirs/<SUBJECT>/batch.yaml \
  --design-root <DESIGN_ROOT>
```

命令逐 session 检查设计并更新 `pipeline.yaml` 与 `batch_manifest.tsv`。若该 session
的 BIDS 已存在，同时生成 `events.tsv`。缺少设计的 session 会列入
`missing_sessions`，内容冲突或无法推导非负 `drop_last_trs` 的设计会列入
`rejected`；两者都会使命令返回非零，已成功匹配的 session 结果仍会保留。

先只重跑 BIDS Validator，使最终 BIDS QC 覆盖新增事件文件：

```bash
fmri-agent run-batch \
  --batch workdirs/<SUBJECT>/batch.yaml \
  --stage bids_validate \
  --force bids_validate
```

再完成设计对齐：

```bash
fmri-agent run-batch \
  --batch workdirs/<SUBJECT>/batch.yaml \
  --stage validate_design
```

验收条件为每个 run 的 `functional volumes - drop_last_trs == design rows`。设计文件
只属于 `validate_design` 及后续阶段的签名；单纯从 pending 变为有效设计不会使
DICOM→BIDS、T1/场图或功能预处理失效。

## 7. 状态、恢复和强制重跑

每个 session 的状态保存在自己的 `state.sqlite`。`run-batch` 使用稳定 run ID
`<subject>-<session>`，每次从依赖链起点检查状态，但只执行不可复用阶段。

复用要求：

- 配置分区签名一致。
- 原始数据、相关外部输入、实现和工具链指纹一致。
- 已登记产物的路径、size 与 mtime 一致。

`--force <stage>` 只应在明确需要重建该阶段时使用，且 force stage 必须位于目标
stage 的依赖链中。BIDS 复验可 force `bids_validate`；影像产物不得为了刷新报告而
无依据强制重建。

批量报告写入 `batch_run_<stage>.json`。默认首个失败即停止；只有在希望收集所有
独立 session 错误且能接受后续失败时才使用 `--continue-on-error`。Ctrl-C 不会被
批量错误处理吞掉。

## 8. 输出、Git 与隐私

```text
workdirs/sub-XX/
├── batch.yaml
├── batch_manifest.tsv
├── ses-01/
│   ├── pipeline.yaml
│   ├── state.sqlite
│   ├── bids/
│   ├── preproc/
│   ├── qc/
│   └── logs/
└── ses-02/
    └── ...
```

整个 workdir、DICOM、NIfTI、设计数组、状态库、日志和运行时 QC 均不得纳入 Git。
代码、测试、README、协议和不含受限路径的示例可同步。

`pipeline.yaml`、manifest 和命令日志包含原始路径，必须按受限研究数据管理。
finalization 会清理已知 sidecar 字段和临时转换树，但不会对 T1 做 defacing，也不
构成公开发布级匿名化。对外共享需在独立副本上执行机构批准的去标识流程，并重新
运行 Validator 和人工影像检查。

## 9. 历史参考比较

只有存在可信历史输出时才执行：

```bash
fmri-agent verify-reference \
  --config <SESSION_WORKDIR>/pipeline.yaml \
  --reference-preproc-root <READ_ONLY_REFERENCE_PREPROC_ROOT>
```

新被试没有历史输出时，程序化验收通过不等于“与历史逐字节一致”。默认使用逐 run
BIDS `SliceTiming`；当验收目标明确要求复现原脚本时，必须显式提供原
`tcustom_epi.txt`。固定文件会校验条目数和取值范围，其内容也纳入 fingerprint。

## 10. 新被试检查清单

1. 将该被试所有 session 采集目录放在同一个父目录下，原始数据保持只读。
2. 运行一次 `plan-batch`，不要为 40 个 session 手工写 40 份配置。
3. 核对时间排序、`ses-01` T1、全部 run 映射和共享结构像来源。
4. `confirm-batch` 后依次运行 BIDS、T1/场图和功能预处理 QC 门。
5. 设计未到时停在 `preprocess_func`。
6. 设计到位后执行 `attach-design`、强制 BIDS 复验和 `validate_design`。
7. 保存每个 session 的 reviewer、时间、pass/fail 和备注。
8. 不运行 `--stage all`，除非后续阶段另有独立批准和验收协议。
