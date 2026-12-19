# 通用检查的出处与适用边界

核验日期为 2026-12-19 UTC。编号与[清单](checklist.md)和[排除表](exclusions.md)对应。版本取本次核对的版本。可变网页给出章节或字段，带版本的源码行号按对应发行包记录。外部出处说明工具或流程原有行为，本项目的计分与后续处置另列。

## V · BIDS Validator 1.15.0

[V1 · 官方发布页](https://github.com/bids-standard/bids-validator/releases/tag/v1.15.0) 的标签指向 `250e52c`。对照本地 npm `bids-validator@1.15.0` 的 package.json，gitHead 为 `250e52c4e611c41e6360873cbfaada65ab0eddb9`。核对的是 Node CLI 内嵌源码和发行包实际分支，未用另一个版本的 schema 推断行为。相关源码链接按该版本定位，行号来自 `dist/commonjs/cli.js.map` 的 sourcesContent。部分 GitHub 单文件网页未能直接在线展开。FSL 与 Nipype 的部分文档仅核到官方检索摘录，对直接程序的解释以随安装提供的源码为准。

| 编号 | 原始定位 | 可以核对的内容 |
|---|---|---|
| V2 | [validators/nifti/nii.js](https://github.com/bids-standard/bids-validator/blob/v1.15.0/bids-validator/validators/nifti/nii.js#L825-L1168) 第 832、844–855、997、1015、1040、1077、1110–1135、1162 行和[比较函数](https://github.com/bids-standard/bids-validator/blob/v1.15.0/bids-validator/validators/nifti/nii.js#L1386-L1396) | 缺 events、层时间缺失及长度、TR 字段互斥与单位、三位小数比较、层时间严格大于 TR |
| V3 | [validators/events/events.js](https://github.com/bids-standard/bids-validator/blob/v1.15.0/bids-validator/validators/events/events.js#L37-L112) 的 checkDesignLength，尤其 52、67–70、87–105 行 | 任务路径、头部 volume 数、侧车 TR、最后一个非空行第一列与长短设计警告 |
| V4 | [validators/headerFields.js](https://github.com/bids-standard/bids-validator/blob/v1.15.0/bids-validator/validators/headerFields.js#L90-L295) 第 99、170、230、258、274 行 | BOLD 维数错误、相似文件头字段相对众数的差异警告 |
| V5 | [utils/issues/list.js](https://github.com/bids-standard/bids-validator/blob/v1.15.0/bids-validator/utils/issues/list.js) 以数值代码为键，例见 86、472、484 行 | 检查代码和严重性。保留 66 的原始拼写 GREATOR |

下表校验值只覆盖该发行包，不涉及研究数据。

| 发行文件 | SHA-256 |
|---|---|
| dist/commonjs/cli.js | `5aaeecc155efef20b29be3cbf2d3b9b125d98373eaed067605528436582397d0` |
| dist/commonjs/cli.js.map | `c26730393ac94f50a8185cae2e41de179ebe44b66863f8296e671b26747d14d1` |

## B · 元数据及事件

- [B1 · BIDS 1.9.0 MRI](https://bids-specification.readthedocs.io/en/v1.9.0/modality-specific-files/magnetic-resonance-imaging-data.html)。Functional imaging 的文件名模板及 RepetitionTime、VolumeTiming 条目规定任务实体和时间单位。RepetitionTime 需与换算单位后的 NIfTI 时间间隔一致。SliceTiming 和 SliceEncodingDirection 条目规定秒、起算点、切片轴与负向顺序。规范和 V1 的具体比较精度、警告级别分开解释。
- [B2 · BIDS 1.10.0 Task events](https://bids-specification.readthedocs.io/en/v1.10.0/modality-specific-files/task-events.html)。表中 onset、duration 和表后关于丢弃初始帧的说明。以第一帧实际存入数据文件的开始时刻为零点，允许负 onset，单位秒。

## L · 日志和时钟

- [L1 · WU-Minn HCP S1200 手册](https://www.humanconnectome.org/storage/app/media/documentation/s1200/HCP_S1200_Release_Reference_Manual.pdf#page=46) 的 task fMRI E-Prime TAB.txt 与 EV 文件段，说明从每个 run 的行为记录派生 FSL EV。配套[附录 VI](https://www.humanconnectome.org/storage/app/media/documentation/s1200/HCP_S1200_Release_Appendix_VI.pdf#page=3) 的 Gambling、Emotion 和 Working Memory 字段表列出同步时刻、刺激时间和条件。用首 TR 的同步时刻将 E-Prime 时钟转换为相对时间。事件生成有出处。自采任务的字段、栅格化和不等时自动重建属于项目规则。
- [L2 · Psychology Software Tools，Onset Delay，25779](https://support.pstnet.com/hc/en-us/articles/360011419354-TIMING-Onset-Delay-25779)。2019-04-17 版，适用于 E-Prime 1.x、2.0、3.0，见 What is Onset Delay。计划和实际时刻之差以毫秒记录，不能据此确定硬件时延或独立扫描时钟。
- [L3 · ABCD 文档 7.0.3，GE E-Prime 时序](https://docs.abcdstudy.org/v/7_0_3/documentation/imaging/type_tfmri.html#e-prime-timing-errors-for-ge-scanners)。该节三段依次定义首个至第 16 个触发的预期间隔、漏脉冲处理和其余偏差的排除规则。
- [L4 · ABCD 文档 7.0.3，E-Prime 文件与影像配对](https://docs.abcdstudy.org/v/7_0_3/documentation/imaging/type_tfmri.html#mismatched-e-prime-output-files-and-imaging-data)。相邻的独立章节讨论程序启动日期时间与 DICOM、match_indicator 以及 tdiff__ign_indicator。这里用分钟尺度并处理夏令时和持续钟差。

## G · 设计和数据

- [GL1 · GLMsingle Python 文档](https://glmsingle.readthedocs.io/en/latest/python.html) 的 fit 参数 design、data、tr。页面标注 0.0.1。运行接口按本地 Python 包 1.2 再核对，[源项目](https://github.com/kendrickkay/GLMsingle) 的 `glmsingle/glmsingle.py` 第 307–341、414、601–605 行与 `glmsingle/check_inputs.py` 第 32–43、61–65、87–101 行。发行元数据指向本地安装目录，没有上游提交号，按文件哈希固定。文档要求长度匹配，Python 1.2 实现会警告并截短。
- 本机 1.2 的 glmsingle.py SHA-256 为 `b0a4a09c0cf910d8f89ea7d87351ae12e7904b0a2c8a008a180addbff3172fa1`，check_inputs.py 为 `81eb8e684d861d6374e106e5f97bf990f4f0df9f967cc5a6024340e17c67cfa1`。

## M · 运动和层时间

- [M1 · fMRIPrep 23.2.0 输出](https://fmriprep.org/en/23.2.0/outputs.html)。Confounds 中的 Outlier detection 与运动尖峰回归量段，见 framewise_displacement 和 --fd-spike-threshold。该工具的默认尖峰规则还含 DVARS 分支。单独引用 FD 分支时保留其名称和单位。
- [M2 · Patel 等 2014，Framewise Displacement，式 18](https://pmc.ncbi.nlm.nih.gov/articles/PMC4068300/)。逐参数差的绝对值求和、旋转半径 50 mm 和首帧填零。原式对角度乘 π/180，输入为弧度时不重复换算。
- [M3 · FSL MCFLIRT](https://fsl.fmrib.ox.ac.uk/fsl/docs/registration/mcflirt.html) 的 -plots / .par 说明和 [Motion outliers](https://fsl.fmrib.ox.ac.uk/fsl/docs/registration/motion_outliers.html) 的 --fd。在线指南按访问日记录。本机 FSL 6.0.5（9e026117）`bin/fsl_motion_outliers` 第 316–335、363–375 行核对 50 mm 与阈值来源。不能把 fMRIPrep 的 0.5 mm 写成 FSL 默认。
- [M4 · FSL FEAT 指南](https://fsl.fmrib.ox.ac.uk/fsl/docs/task_fmri/feat/user_guide.html) 的 Pre-stats，Slice timing correction 段，给出以 TR 为单位的位移和零位移含义。本机 FSL 6.0.5（9e026117）`src/slicetimer/slicetimer.cc` 第 112–116、159–161、174–177、202–205 行读入 --tcustom 并在时间索引加偏移的位置插值。该文件 SHA-256 为 `c3c411b507e4a37c6bc603da6763324cc9adfe22858a0d8baef62255df314aff`。
- [M5 · Nipype 1.4.0 的 FSL SliceTimer 接口](https://nipype.readthedocs.io/en/1.4.0/interfaces/generated/interfaces.fsl/preprocess.html)。custom_timings 的历史描述列出 0 到 1、0.5 无位移，与 M4 直接程序语义有别。保留这条相反资料，不用它替代本机源码或 BIDS 定义。
