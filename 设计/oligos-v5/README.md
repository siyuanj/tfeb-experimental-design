# oligos-v5：qPCR 引物与 siRNA 靶点（计算设计）

范围：只是计算设计与核查，没有合成或实验验证。2026-12-05 生成；生成与核查脚本在 `scripts/B-oligos/`。突变引物（`mutagenesis_*`）由另一个脚本产生，不在本目录的核查范围内。

## 文件

| 文件 | 内容 |
|---|---|
| `qpcr_primers.tsv` | 15 个 qPCR assay 的最终引物、Tm、GC、扩增长度、位置、跨越方式、BLAST 结果 |
| `sirna_targets.tsv` | 6 个基因各 2 个 siRNA（19-nt 靶点、含 dTdT 的正义/反义链）和 siNC 行 |
| `verification.json` | 独立复核记录：逐项检查结果、工具版本、参数、输入文件 SHA-256、已知限制 |
| `qpcr-candidates.json`、`sirna-candidates.json` | 设计阶段的全部候选（每个 assay 3 对，每个基因 24–40 个靶点） |
| `qpcr-selection.json`、`sirna-selection.json` | 选择依据：每个入选项的筛选标志和排序键 |
| `ncbi/` | 所用 RefSeq 记录（GenBank）：人 mRNA、TFEB 的 5 个转录本和 15 个基因的基因组区段 |
| `blast/` | NCBI BLAST 原始响应（gzip XML）、查询 FASTA、解析后的 `*-specificity.json`；`sirna-round1…3` 是被弃用的早期轮次，仅作存档 |

## 复现

在项目根目录运行，解释器为 `.venv-plasmid/bin/python`，一律加 `-I`：

```bash
PY="/Volumes/Work/课程/10-18 分子生物学实验/.venv-plasmid/bin/python"
"$PY" -I scripts/B-oligos/design_qpcr_primers.py design
"$PY" -I scripts/B-oligos/blast_specificity.py primers          # 大请求在 NCBI 停滞时改用 primers-batches
"$PY" -I scripts/B-oligos/design_qpcr_primers.py finalize
"$PY" -I scripts/B-oligos/design_sirna_targets.py design
"$PY" -I scripts/B-oligos/blast_specificity.py sirna
"$PY" -I scripts/B-oligos/design_sirna_targets.py finalize
"$PY" -I scripts/B-oligos/verify_oligos.py
```

`ncbi/` 与 `blast/` 的缓存不会被覆盖：已有缓存时只重新解析，不重新联网；要重新比对必须先移走对应文件。

## 选择规则

- 引物：primer3-py（SantaLucia）；50 mM 单价离子、1.5 mM Mg²⁺、0.6 mM dNTP、50 nM 引物；Tm 58–62 °C、GC 40–60 %、扩增 70–150 bp、3′ 端 GC 夹、无 4 连续同碱基、发夹 Tm < 45 °C、二聚体 ΔG > −8 kcal/mol、3′ 端 ΔG > −5 kcal/mol。
- 跨内含子：用 RefSeq 外显子注释与基因组记录判定；跨外显子连接处的引物两侧锚定 ≥ 4 nt 且 5′ 侧 ≥ 7 nt；不含连接处引物的引物对要求基因组产物 ≥ 1000 bp。
- TFEB 三个 assay：3′ UTR（单外显子，检测全部 5 个转录本，不在任何质粒上）；CDS 共有区（跨内含子，检测内源 mRNA 和全部 12 个 TFEB 质粒的转基因）；载体–TFEB 连接处（只检测转基因）。
- 对 5 个 TFEB 转录本和 13 个质粒 GenBank 文件做精确序列 in-silico PCR。
- BLAST：`blastn`，`refseq_rna`，`Homo sapiens[organism]`，word size 7，E 100，不过滤，200 hits。引物要求目标基因之外无可成 ≤ 4000 bp 产物的位点（每条引物 ≤ 2 个错配）。
- siRNA：只选 3′ UTR 的 19-nt 靶点，按 4 级 Ui-Tei/GC 规则分层（TFEB 的 3′ UTR GC 高，放宽到第 5 级、GC 最高 60 %），Reynolds 8 项评分，避开 qPCR 扩增区。BLAST 的引导链（反义链）标志决定入选，过客链（正义链）标志只参与排序。

## 限制

- BLAST 只比对人 RefSeq RNA，没有筛基因组、加工假基因或 SNP。
- Tm 是最近邻估计，不是实测值；扩增效率、熔解曲线和动态范围都没有测过。
- siRNA 未经实验验证；`siTFEB-2` 保留 1 个引导链弱标志（FZD7 NM_003507，16/19，种子区匹配），`siTFE3-1` 有 7 个过客链标志，须以免疫印迹和 RT-qPCR 确认敲低与特异性。
- TFEB 3′ UTR assay 不跨内含子，需要 no-RT 对照。
- `blast/` 约 6 MB（原始 XML 已 gzip）。
