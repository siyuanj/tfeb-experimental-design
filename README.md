# TFEB 综合实验设计

本项目协作编写一份英文分子生物学综合实验设计报告：克隆人 TFEB，在 HeLa 细胞中复现营养依赖性定位，并检验 C 端位点、EGFP 标签与刺激方式的交互影响。最终交付为英文 PDF，所有细胞实验结果均为预期结果，不代表已完成实验。

作者为蒋思源、宋子研；英文署名暂用 **Siyuan Jiang / Ziyan Song**，学号与实际作者贡献待确认。

用户在 2026-10-25 要求扩展课程作业工作量及对照实验，当前范围包括 TFEB 构建与定位、时间过程和营养恢复、三类点突变、机制/敲低救援及功能验证设计。该要求替代早期的基础方案范围。已有研究依据与阅读入口见 [文献调研](文献调研/README.md)。

## 当前状态

2026-10-25 扩展版包含十张 SnapGene Viewer 原生质粒图、十幅正文图、十一类核心对照问题，以及十二个核心模块和五个研究模块，统一使用 ggsci NPG/nrc 配色（受 Nature Reviews Cancer 启发，不是 Nature 强制配色）。核心五种条件为 EGFP-only、WT、S211A、S142A、S142A/S211A；研究扩展新增 3A/3T 融合及 WT/3A/3T 无标签构建，组成 18 条件的突变 × 标签 × 刺激比较。完整设计见 [对照扩展](docs/10-25%20对照实验与论文图版扩展.md)、[机制延伸与画图依据](docs/10-25%20机制延伸与流程图重绘.md)、`设计/controls-v2/`、`设计/research-v3/` 和最新 STATUS。所有细胞实验仍为拟开展；确切 siRNA/qPCR 设计、抗体性能与试剂 pilot 未完成。

2026-10-25 审稿视角复查进一步补齐融合结构混杂、稳态 RNA/转录速率区别、TFE3 代偿、完整敲低/救援对照及统计规则。18 个研究条件加对照后主实验为 45 条件，第二条 siRNA 确认 39 条件；六天、每条件两培养孔的最低规模为每 assay/endpoint 1,008 孔，另计 pilot 和机制追加。详见 [审稿复查与修订](docs/10-25%20审稿视角复查与修订.md) 及 `设计/research-v3/condition-plan.tsv`。这些是计划量，未做湿实验。

2026-10-25 Claude 独立复查进一步补设计：主要估计量改为架构依赖的 3A 效应 A_M、A_T 及其差 C，新增 Akt/S467、HeLa 缺 LKB1、主终点靶基因预选、TFE3 背景前置、数值成功标准等，并重新设计两个 linker-only 质粒（`设计/linker-v4/`，条件模块 R06）。正文同时删除防御性写作，重画时间表与研究设计图。详见 [Claude 独立审稿复查](docs/10-25%20Claude独立审稿复查与措辞修订.md)。

2026-12-05 补齐评分点缺口：新增 Q5 定点突变引物（11 条、10 个反应）、15 个 qPCR assay 与 6 个基因各 2 条 siRNA 的序列、独立的材料与试剂表，并新增研究模块 R07（4×CLEAR 双荧光素酶报告基因）和 R08（HEK293 第二细胞系）。所有寡核苷酸与质粒都是计算设计并经 in silico 核查，没有订购、合成或实验验证。依据与限制见 [补充项设计依据](docs/12-05%20补充项设计依据.md)。学号不入库：提交版用 git 忽略的 `报告/submission.tex` 构建，入库的 `报告/main.pdf` 只含姓名。

2026-12-11 报告改为“正文 + 补充材料（SI）”结构：正文（双栏）只讲设计与预期结果，材料与试剂、克隆与细胞方法、全部寡核苷酸表、质粒图和执行计划移到参考文献之后的 SI（编号 S1–S6，单栏）；PDF 共 28 页。实验设计、估计量与计数没有改变。过程与核验见 [STATUS](docs/STATUS.md)。

以下为已合并 B-v1 的历史基线；其独立验收不自动覆盖本次新增细胞方案。

截至 2026-10-23，B 的 P0–P9 已完成并通过父会话独立总验收，[PR #4](https://github.com/siyuanj/tfeb-experimental-design/pull/4) 已合并到 `main`；交付见 [验收记录](docs/B验收记录.md)。B-v1 固定为人 TFEB `NM_007162.3` / `NP_009093.1`、pEGFP-N1 空载体 `U55762.1` 与 C 端 EGFP 融合。序列设计经本地独立路径验收：最终质粒 6134 bp，融合蛋白 722 aa，理论未修饰平均质量约 80.425 kDa；英文 PDF 为 14 页。阶段结果以 [B 执行进度](docs/B执行进度.md) 与 [STATUS](docs/STATUS.md) 的实际证据为准。

整篇报告仍是工作稿：细胞方法和对照框架已补齐，确切寡核苷酸/试剂与 pilot、身份信息、真实个人贡献及课程提交要求尚待完善。计算和图表均是设计预测，没有湿实验数据。详见 [课程要求与待办](docs/10-23%20课程要求与待办.md) 和 [B 给 A 的交接](docs/B交接给A.md)。

## B 部分执行入口

蒋思源负责的 B 部分按 [详细执行计划与产出验收](docs/10-23%20B部分执行计划.md) 的 P0–P9 推进。新会话使用 [执行指令](docs/10-23%20B部分新会话指令.md)，并先读最新 [执行进度](docs/B执行进度.md)，避免重复已完成步骤。

用户已明确：**本项目不使用 UF，少量序列分析和报告工作在本地完成；不再处理 MacBook 同步。** 完成 B 所需的 A 内容可以一并补齐，不需要等 A 先完成。已完成工作统一归入 `main`，后续协作从最新 `main` 新建功能分支；完整阶段清单保留于 `docs/B执行进度.md`，不以单个 ready 文件或成功编译代替最终验收。

## 文件入口

| 路径 | 用途 |
|---|---|
| `报告/main.tex` | 英文报告主文件 |
| `报告/sections/` | 按章节拆分的正文，便于两人分别编辑 |
| `报告/references.bib` | 共用参考文献库 |
| `资料/原始提纲/TFEB_Experimental_Design_Outline.docx` | 保留不变的原始提纲 |
| `docs/10-23 课程要求与待办.md` | 课程要求来源、缺项及待确认事项 |
| `docs/10-23 模板来源.md` | ElegantPaper 固定版本、许可及编译说明 |
| `文献调研/` | 文献总报告、检索记录和分类阅读笔记；2026-10-25 范围更新见目录入口 |
| `设计/construct_spec.json`、`construct.gb`、`construct.fasta` | 唯一设计参数及可导入序列工具的最终构建 |
| `设计/primers.tsv`、`expected_fragments.tsv`、`sanger_coverage.tsv` | 完整引物、鉴定预测及测序覆盖 |
| `设计/linker-v4/` | R06 条件模块的两个 linker-only 质粒（WT/3A，5,417 bp）、清单与独立核查 |
| `设计/oligos-v5/` | 突变引物（`mutagenesis_*`）、qPCR 引物（`qpcr_primers.tsv`）、siRNA 靶点（`sirna_targets.tsv`）、核查记录、NCBI 记录与 BLAST 缓存；入口 `README.md` |
| `设计/reporter-v5/` | R07 的 pGL3P-4xCLEAR 与突变对照质粒（GenBank/FASTA）、报告寡核苷酸与核查 |
| `scripts/B-oligos/` | 上述寡核苷酸的设计、BLAST、核查脚本，及生成报告表格的 `write_oligo_tex.py` |
| `资料/B来源索引.tsv`、`资料/序列/` | 来源台账、带版本原始记录与派生参考序列 |
| `scripts/B-sequence/`、`scripts/B-methods/`、`scripts/B-figures/` | 可复算序列、方法与图表；运行前阅读对应说明 |

课程课件不上传公开仓库；本仓库只保留与完成作业有关的要求摘要。

## 两人协作

公开仓库：[siyuanj/tfeb-experimental-design](https://github.com/siyuanj/tfeb-experimental-design)。宋子研尚未注册 GitHub，协作者权限尚未添加；注册并提供账号后再添加。

1. 每次开始工作先读取项目规则与 `docs/STATUS.md`，检查自己的未提交改动，再拉取远端最新内容。
2. `main` 保留稳定版本；从最新 `main` 创建功能分支，通过 Pull Request 合并。
3. 按下表编辑各自负责的 `sections/` 文件；共同文件如 `main.tex` 和 `references.bib` 修改前先协调。
4. 提交只包含本次相关改动。PR 说明改了什么、核查了什么、还有哪些未定项；合并前检查 PDF 与引用。

### 已确定的计划分工

| 作者 | 计划负责范围 | 主要章节文件 |
|---|---|---|
| 蒋思源（B） | CDS、载体与融合方向；引物与 PCR；酶切连接、DH5α 筛选、Sanger；质粒和克隆流程图；对应预期结果、方法及文献 | `methods-cloning.tex`、`results-cloning.tex` |
| 宋子研（A） | 摘要与关键词；TFEB、自噬/溶酶体、mTORC1 背景和假设；HeLa 培养转染、饥饿/Torin1、显微/DAPI、N/C 定量统计、Western blot；对应结果、讨论、局限及文献 | `abstract.tex`、`background.tex`、`methods-cell.tex`、`results-cell.tex`、`discussion.tex` |

文件位于 `报告/sections/`。`design.tex` 汇总两部分方法，`expected-results.tex` 汇总两部分预期结果；`declarations.tex` 与 `references.bib` 共同维护。

B 可以先独立完成克隆设计；固定载体、融合方向、完整序列及预期蛋白大小后，将这些信息交给 A 用于细胞实验与 Western blot 设计。上述是 **planned contributions**，最终 Author Contributions 按真实完成的工作填写。

如 B 设计需要修改摘要、背景、细胞检测接口或讨论中的相关内容，可按用户授权直接补齐，并记录实际改动；宋子研已有修改仍需保留。A 中独立未完成项不阻塞 B，但必须在最终交付时明确列出。

## 编译

使用 ElegantPaper **v0.12**，英文模式，参考文献后端显式设为 `bibend=bibtex`。在 `报告/` 下可使用 Tectonic：

```bash
tectonic -X compile main.tex
```

或使用 XeLaTeX 与 BibTeX：

```bash
xelatex main.tex
bibtex main
xelatex main.tex
xelatex main.tex
```

上述是项目约定的构建方式，实际已验证的环境与结果以 STATUS 为准。模板官方默认 Biber；本项目选用 BibTeX 是为了兼容 Tectonic 与 XeLaTeX 两条构建路径，详见 [模板来源](docs/10-23%20模板来源.md)。

## 本地复算与版本绑定

复用旧课程已安装的本地质粒环境，解释器为 `/Volumes/Work/课程/10-18 分子生物学实验/.venv-plasmid/bin/python`，不修改该环境。依赖实测版本记录于 `设计/environment.json`；其他机器应按记录建立等效环境，不能直接照用此机器路径。

序列复算顺序及长度定义见 [序列说明](scripts/B-sequence/README.md)。科学输入与派生文件通过 `docs/协作/sequence-ready.json`、`methods-ready.json`、`report-ready.json` 逐阶段绑定 SHA-256。重新生成序列或方法可能改变文件哈希；先撤回受影响的 ready，再按依赖重验，不能混用旧图、旧 PDF 和新序列。

主线最终结构核查命令为 `python scripts/B-audit/final_audit.py`，只读取科学文件并写出独立核查 JSON；须在三个阶段均就绪后运行。它不代替科学审阅、逐页目视或 Git/PR 交付检查。
