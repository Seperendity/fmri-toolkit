# Release Checklist

此清单用于准备 `fmri-toolkit` 的每个版本。勾选项必须有可复核证据；GitHub
`Release gate` 通过只代表代码和 Python 包门禁通过，不代表真实 fMRI 数据已经通过
科学质量审核。

当前包元数据为 `0.1.0`、开发状态为 Alpha，尚未创建正式版本标签。

## Repository controls

- [x] `main` 要求 `Release gate` 成功，且管理员不能绕过。
- [x] `main` 禁止 force-push 和删除。
- [x] CI 在 `main`、`dev`、目标为两者的 pull request 和 `v*` 标签上运行。
- [x] CI 覆盖 Ruff、Python 3.9/3.12/3.14、构建、Twine 和 wheel 安装 smoke test。
- [ ] 为本次候选记录 commit SHA 和对应的绿色 GitHub Actions run URL。

## 1. Define the candidate

- [ ] 明确发布等级：Alpha、RC 或 stable。
- [ ] 选择符合 PEP 440 的版本号；未完成科学验证时不得标记 stable。
- [ ] 同步 `pyproject.toml` 与 `fmri_pipeline/__init__.py` 中的版本号。
- [ ] 更新 `Development Status` classifier，使其与发布等级一致。
- [ ] 将 `CHANGELOG.md` 的 `Unreleased` 内容移动到带日期的版本章节。
- [ ] 冻结候选 commit；候选冻结后只接受有独立说明的发布阻断修复。

## 2. Verify code and package

- [ ] 候选 worktree 干净，并与远端候选分支一致。
- [ ] 候选 commit 的 `Release gate` 全部通过且无弃用警告。
- [ ] 检查 sdist 和 wheel 内容，不包含本地配置、工作目录、日志或受限数据。
- [ ] 从 CI artifact 在全新环境安装 wheel，并运行 `fmri-agent --help`。
- [ ] 核对最低 Python 版本和最新受支持 Python 版本的安装结果。
- [ ] 审核运行时依赖和外部工具兼容范围；必要时增加版本下限或上限。

本地复现门禁使用：

```bash
python -m pip install -e '.[dev]'
python -m pip install build twine
python -m ruff check .
python -m pytest
python -m build
python -m twine check --strict dist/*
```

## 3. Verify scientific behavior

- [ ] 在记录完整版本的环境中运行代表性真实数据；确认 dcm2bids 3.2.0、dcm2niix
  v1.0.20250505，并记录 Python、BIDS Validator、FSL、FreeSurfer 和 GLMsingle 版本。
- [ ] 运行 `plan-batch`、`confirm-batch` 和全部目标 session 的滚动预处理。
- [ ] 为每个 session 生成人工审核过的预处理 QC，并保存 reviewer、时间和结论。
- [ ] 对同一输入比较顺序预处理与 rolling-10 输出，包括数组、shape、affine、header、
  有限值、metadata 顺序和容许范围内的数值差异。
- [ ] 分别验证独立 session GLM 和 cross-session GLM 的 surface、beta、trial 顺序、
  condition ID、session offset 和恢复行为。
- [ ] 记录运行时间、CPU、RSS、预留内存、I/O、失败和重试遥测。
- [ ] 验证中断、恢复、坏产物隔离、并发 writer 拒绝和依赖失败路径。
- [ ] 完成多 session 混合 run 数量场景和 SIGINT 重型进程树终止验收。
- [ ] 逐项接受或修复
  [标准处理协议的已知限制](STANDARD_PROCESSING_PROTOCOL.md#10-执行检查清单与已知限制)。

## 4. Review documentation and privacy

- [ ] README 的安装、快速开始和 CLI 命令与候选 commit 一致。
- [ ] 标准处理协议与默认参数、输入契约、输出结构和已知限制一致。
- [ ] CHANGELOG、版本号、发布日期和 release notes 一致。
- [ ] 文档中没有本机绝对路径、已删除分支、临时 worktree 或内部操作记录。
- [ ] Git 跟踪内容不包含 DICOM、NIfTI、设计数组、状态库、日志、身份信息或访问凭据。
- [ ] 对外共享的任何影像副本已经过机构批准的去标识流程；T1 在需要时完成去面部处理。

## 5. Publish

- [ ] 将已经通过 `Release gate` 的候选提交更新到受保护的 `main`，不得绕过保护规则。
- [ ] 在 `main` 上再次确认 `Release gate` 成功。
- [ ] 创建带说明的 `v<VERSION>` 标签；标签触发的 `Release gate` 必须成功。
- [ ] 创建 GitHub Release，附上 changelog、已知限制、验证环境和 CI 生成的 sdist/wheel。
- [ ] 如果发布到包索引，使用可信发布或最小权限凭据；当前 CI 不自动上传到 PyPI。
- [ ] 从最终发布渠道重新安装并运行 CLI smoke test。
- [ ] 保存 release URL、tag、commit SHA、artifact digest 和验证记录。

## Current blockers for stable 0.1.0

- 尚未确定先发布 Alpha/RC，还是直接准备 stable `0.1.0`。
- 真实数据下 rolling 与 sequential 预处理的数值等价性尚未形成发布证据。
- 完整资源 benchmark、多 session 混合 run 场景和 SIGINT 进程树验收尚未关闭。
- 发布验证环境尚需按冻结的 dcm2bids 3.2.0、dcm2niix v1.0.20250505 基线重建并
  保存可复现的环境清单。
