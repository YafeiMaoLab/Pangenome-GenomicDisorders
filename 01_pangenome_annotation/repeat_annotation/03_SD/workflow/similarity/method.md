# SD-associated k-mer database construction and window scoring

## 中文方法

### 1. 构建同源序列 k-mer 数据库

以 HPRC2 单倍型的同源序列注释作为主要建库来源。对每个单倍型，先合并 SEDEF 注释的同源区间，再使用 BEDTools subtract 去除 TRF 和 RepeatMasker 注释覆盖的部分，并提取剩余序列。这样可以减少串联重复及其他常见重复序列对后续打分的影响。

使用 meryl 对每个单倍型提取的序列进行 **21-mer 计数**，再通过 `meryl union-sum` 合并各单倍型的计数。最终保留**累计出现次数 fre >4，即至少出现5次的21-mer**。每条 k-mer 与其反向互补序列统一为字典序较小的形式，并将保留的不同 k-mer 存储为集合，用于后续查询。

这里的 fre 是所输入序列中的**累计出现次数**，包含同一单倍型内的多次出现。由于建库前没有将每个单倍型的计数转换为存在或缺失，fre 不能直接解释为携带该 k-mer 的单倍型数量，也不能直接称为等位基因频率 AF。以398个单倍型归一化时，最低保留计数对应 5/398≈0.0126，但这仍然是归一化出现次数，并不表示单倍型携带频率≥1.26%。

### 2. 计算窗口的数据库命中比例

对每个窗口的序列提取不同的 canonical 21-mer，排除包含 N 的 k-mer；单倍型序列打分时还排除包含删除占位符 D 的 k-mer。相同 k-mer 在一个窗口内重复出现时只计一次。设单倍型 m 在窗口 n 的 k-mer 集合为 K_mn，数据库集合为 D，则基本得分为：

\[
H_{mn}=\frac{|K_{mn}\cap D|}{|K_{mn}|}.
\]

该得分表示**窗口中有多少比例的不同21-mer能在同源序列数据库中找到**。分数越高，说明窗口包含的数据库支持序列越多。它是基于 k-mer 的同源序列关联得分，不是序列比对一致率，也不是经过概率校准的同源概率。窗口没有有效 k-mer 时记为缺失值 `.`。

### 3. 边界调整后的参考与非参考部分打分

窗口经过图路径定位和边界调整后，实际参与计算的区间长度可能发生变化。**调整后区间长度小于2 kb时，直接使用基本得分 H_mn；长度至少为2 kb时，分别计算与参考共有部分和非参考部分的贡献。**

设 R_n 为对应参考窗口的不同 canonical 21-mer 集合。参考共有部分的得分为：

\[
S^{r}_{mn}=\frac{|K_{mn}\cap R_n\cap D|}{|R_n|}.
\]

它衡量单倍型中保留的、同时获得数据库支持的参考 k-mer，占全部参考窗口 k-mer 的比例。

非参考部分的得分为：

\[
S^{a}_{mn}=\frac{|(K_{mn}\setminus R_n)\cap D|}{|K_{mn}\setminus R_n|}.
\]

它衡量单倍型窗口中参考窗口没有的 k-mer，有多少比例获得数据库支持。这里的“非参考”由 k-mer 集合差定义，并不只指插入序列。

最终得分为：

\[
S_{mn}=\min(S^{r}_{mn}+S^{a}_{mn},1).
\]

两个分量都可计算时相加，并将最大值限制为1；只有一个分量可计算时使用该分量；两个分量都无法计算时记为缺失。该规则有助于同时反映参考共有序列和单倍型特有序列中的数据库支持信号。

### 4. 跨单倍型汇总与候选区域筛选

窗口得分汇总为窗口×单倍型矩阵，并计算每个窗口的最大得分。流程另计算去除5%以下和95%以上分位数之外数值后的标准差，用于描述单倍型间的得分差异。

在 `02.inter_sim.smk` 中，窗口最大得分汇总与参考窗口得分经过 `mer.py` 整合后，以**得分≥0.3**筛选候选窗口，并使用 `bedtools merge -d 200000` 合并相邻或相距不超过200 kb的区间，再提取与候选区域重叠的原始窗口。此步骤生成后续 SD 分析的候选范围，合并后的区域不能直接作为最终 SD 边界。`mer.py` 的具体整合逻辑尚未在本次核对中读取。

## English Methods

### Homology k-mer database construction

We constructed a homology k-mer database primarily from homologous sequences annotated in HPRC2 haplotypes. For each haplotype, SEDEF-defined intervals were merged, and portions overlapping TRF and RepeatMasker annotations were removed using BEDTools subtract. The remaining sequences were extracted to reduce the contribution of common repeat sequences to subsequent scoring.

We counted 21-mers in the extracted sequences using meryl and combined counts across haplotypes with `meryl union-sum`. K-mers with a cumulative count greater than four (at least five occurrences) were retained. Each k-mer and its reverse complement were represented by the lexicographically smaller sequence, and distinct retained k-mers were stored as a set for database queries.

The frequency threshold refers to cumulative sequence occurrences, including multiple occurrences within a single haplotype. It therefore does not represent the number or proportion of haplotypes carrying a k-mer. Counts were not converted to presence or absence within each haplotype before aggregation.

### Window scoring

For each window, we generated the set of distinct canonical 21-mers, excluding k-mers containing N and, for haplotype scoring, the deletion placeholder D. Repeated occurrences of the same k-mer within a window contributed once. The basic score was calculated as:

\[
H_{mn}=\frac{|K_{mn}\cap D|}{|K_{mn}|},
\]

where K_mn is the k-mer set for window n in haplotype m, and D is the homology k-mer database. This score measures the fraction of distinct window k-mers supported by the database. It is a database association score rather than an alignment identity or a calibrated probability of homology. Windows without valid k-mers were recorded as missing.

### Scoring after boundary refinement

For intervals shorter than 2 kb after graph-based localization and boundary refinement, we used the basic score H_mn. For intervals of at least 2 kb, we calculated separate contributions from reference-shared and non-reference k-mers:

\[
S^{r}_{mn}=\frac{|K_{mn}\cap R_n\cap D|}{|R_n|},
\qquad
S^{a}_{mn}=\frac{|(K_{mn}\setminus R_n)\cap D|}{|K_{mn}\setminus R_n|},
\]

where R_n is the k-mer set of the corresponding reference window. The reference component measures database-supported reference k-mers retained in the haplotype, relative to all reference-window k-mers. The alternative component measures database support among haplotype k-mers absent from the reference window. These alternative k-mers are defined by set difference and are not restricted to inserted sequences.

The combined score was:

\[
S_{mn}=\min(S^{r}_{mn}+S^{a}_{mn},1).
\]

When only one component could be calculated, that component was used; when neither could be calculated, the score was recorded as missing.

### Across-haplotype summaries and candidate selection

Scores were summarized in a window-by-haplotype matrix. For each window, we calculated the maximum score across haplotypes. The workflow also calculated a standard deviation after excluding values outside the 5th–95th percentile range to summarize variation among haplotypes.

For downstream SD candidate selection, the workflow integrated the maximum-score summary with reference-window scores, retained scores of at least 0.3, and merged intervals separated by no more than 200 kb using BEDTools. Original windows overlapping these merged intervals were retained for subsequent analysis. These merged intervals define candidate search regions rather than final SD boundaries.

## 代码核对记录与稿件使用说明

- **实际使用的数据库已确认。** `scripts/SD/inter_seg.smk` 调用的参考和单倍型打分程序读取 `index_construction/scripts/seg_homo/DB/inter_seg_kmer.pkl`。2026-11-03逐字节比较确认，该文件与 `/home/jmhan/project/HPRC_v2/kmer_accu/20251220_upper_4.kmer.pkl` 完全一致。
- **实际阈值为 >4。** `gene_kmer_v2.sh` 虽有“最终选20”的注释，实际筛选命令为 `awk '$2>4'`；转换脚本将该结果写入 `20251220_upper_4.kmer.pkl`。因此正文采用至少5次，而非至少20次。
- **不要沿用旧稿参数。** 本次读取代码使用21-mer，而非31-mer；SD候选筛选为≥0.3，而非>0.05。建库频次阈值与窗口得分阈值是不同参数。
- **建库来源需精确区分。** 用户说明主要数据来自HPRC2，但所读累加脚本还显式加入T2T-CHM13、CN1和HG002的已有数据库。若这些命令属于最终执行过程，稿件需列出这些额外来源；目前不能仅凭目录名称写成“完全由398个HPRC2单倍型构建”。
- **软件版本。** 本次代码核对未验证实际运行时SEDEF、TRF、RepeatMasker、meryl和BEDTools版本，英文正文未直接沿用旧稿中的版本号。
- **汇总代码注意点。** `inter_seg.smk` 中标准差计算对整个读入数据框调用行函数，输入又可能含导出的索引列；正式报告数值前应确认实际输入列仅包含单倍型得分。此处描述的是预期的截尾标准差方法，尚未核验最终结果是否受索引列影响。
- **本文件范围。** 保留建库、窗口打分及直接相关的候选筛选方法；未沿用旧稿中“25个单倍型后达到饱和”、大窗口进一步细分或不完整图路径如何赋0等未在本次所读代码中完整核实的表述。

### 本次核对的主要代码

- `scripts/SD/02.inter_sim.smk`
- `scripts/SD/inter_seg.smk`
- `/home/jmhan/project/HPRC_v2/kmer_v2/gene_kmer_v2.sh`
- `/home/jmhan/project/HPRC_v2/kmer_accu/SDkmerdb_n.py`
- `/home/jmhan/project/HPRC_v2/run_decom/complex_decom/index_construction/scripts/seg_homo/ref_sim.py`
- `/home/jmhan/project/HPRC_v2/run_decom/complex_decom/index_construction/scripts/seg_homo/sim_correct_s2k_db_n.py`
- `/home/jmhan/project/HPRC_v2/run_decom/complex_decom/index_construction/scripts/seg_homo/inte_sim_refine.py`
