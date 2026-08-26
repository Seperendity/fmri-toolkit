# Changelog

此文件记录面向使用者的重要变化。当前 `dev` 内容仍是未发布的 `0.1.0` Alpha
候选；只有完成 [发布检查清单](RELEASE_CHECKLIST.md)、更新版本状态并创建版本标签后，
才能把条目移动到正式版本章节。

## Unreleased

### Added

- 配置驱动的 DICOM 发现、BIDS 转换、正式验证和 DICOM/BIDS 映射审计。
- 多 session batch 规划、人工确认、设计后补和按 session 选择执行。
- subject 级滚动预处理队列，包含资源准入、任务回执、状态恢复、进程锁和调度遥测。
- 分阶段预处理 QC、自包含 HTML 报告和历史参考结果比较。
- 独立 session GLM 与统一 cross-session Type-D GLM，包括 surface 投影、beta 平滑、
  掩膜导出和 trial/condition/session metadata。
- 基于 GitHub Actions 的 `Release gate`：Ruff、Python 3.9/3.12/3.14 测试矩阵、
  sdist/wheel 构建、Twine 严格检查和安装后 CLI smoke test。
- `plan-batch --external-t1`：在 ses-01 未采集 T1 时完整校验并隔离复制既有 T1，
  对 staged JSON 执行隐私脱敏并分别记录源/staged 哈希；确认和执行前会绑定校验
  batch、config、run manifest 和人工审核 TSV。
- 自动 QC 判读（`qc-judge`）：FD/stdDVARS 定量指标、session 内 robust-z 相对异常、
  PASS/REVIEW/FAIL 决策引擎，以及可插拔的视觉 judge 后端——本地 vLLM
  （OpenAI-compatible）、DeepSeek 官方 API（`deepseek-v4-flash-vision-exp`，
  需 `DEEPSEEK_API_KEY`）和 Codex CLI 订阅授权（`codex exec`）；人工复核闭环
  （`qc-label`/`qc-review`）与 benchmark CSV 导出（`qc-export`）。
- `qc-judge --batch`：一次判读整个 batch，每个 session 使用自己的 `qc_judge`
  配置；未生成视觉报告的 session 记为 `skipped` 而不中断；在 `batch.yaml`
  旁输出汇总 JSON 报告与跨 session 分诊 dashboard（FAIL 优先排序，并链接到各
  session 的人工复核页）。视觉 agent 按 config 去重复用，共享解剖的
  session 级 reportlet 只判读一次。
- `qc-label --runs 02,04,05`：一次给多个 run 写入相同人工判定；任一记录缺失时
  整体拒绝写入（all-or-nothing），并共享同一标注时间戳。

### Changed

- 将原先分散的 BIDS、预处理和 GLM 脚本整合到 `fmri_pipeline` 包和统一
  `fmri-agent` CLI。
- 将跨 session GLM 集成到主包，统一输出锁、恢复身份、manifest 和导出流程。
- Python 包许可证元数据改用 SPDX `MIT` 表达式。

### Removed

- 已被统一流水线取代的 `bids_conversion`、`fMRI_preprocessing` 和 `glm_beta`
  独立入口。

### Known limitations

- 当前支持范围和科学限制见
  [标准处理协议](STANDARD_PROCESSING_PROTOCOL.md#10-执行检查清单与已知限制)。
- 滚动队列与顺序执行的真实数据数值等价性、完整资源 benchmark 和部分中断场景仍是
  正式稳定版发布前的待验证项；详见
  [发布检查清单](RELEASE_CHECKLIST.md) 和
  [动态队列实现说明](docs/development/cross-session-dynamic-queue.md)。
