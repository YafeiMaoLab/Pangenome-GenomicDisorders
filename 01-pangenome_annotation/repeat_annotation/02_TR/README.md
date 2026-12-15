# Pan-VNTR pipeline v2

从已有图预处理开始，运行 REF 位点定位与计数、INS/Other 候选识别、按样本重计数和过滤，输出三张 CN 矩阵。`Snakefile` 是统一入口。`rules/` 包含原生扫描和候选处理规则。`scripts/` 包含这些规则调用的脚本和共享模块，`scripts/legacy/` 提供旧计数实现，`scripts/anchor_union_v3/` 提供重计数批次及校验。环境依赖见 `environment.yaml`。

输入配置只需共享预处理目录、同一图的按样本配对表、样本面板、参考 TRF、参考 FASTA/屏蔽表、可选的样本屏蔽 JSON、染色体、队列和输出目录。面板列为 sample、genome、haplotype、role、fasta、mask、legacy_sample。组装需配有 FAI 并保留 graph 使用的原始坐标。参考 TRF 使用带表头的 BED 坐标表，区域测试应预先限定到目标范围。

小数据示例配置在 `config/TR_exam.yaml`，对应 test 中已准备的 chr7 和 chr10、20 个非参考单倍型。配置使用 Nimbus 上的绝对数据路径。 示例从共享预处理生成样本面板，并直接读取 公共预处理示例自带的 `00_Pan-Preprocessing/examples/data/annotations/CHM13.trf.ALL.bed.gz`。运行命令如下。

```bash
cd /home/jmhan/project/APG/github/test
/home/jmhan/miniconda3/envs/com_decom/bin/snakemake \
  -s ../06_Pan-VNTR/pipeline_v2/Snakefile \
  --configfile ../06_Pan-VNTR/pipeline_v2/config/TR_exam.yaml --cores 40 --rerun-incomplete
```

加 `-n` 查看 DAG。样本重计数批次在候选完成后展开。三张矩阵、过滤记录和运行日志位于 `results/03_TR`，中间文件位于其 `work/`。TR_v3 发布阶段的 CHM13 投影回补仍单独执行。

## 配置字段

复制 `config/TR_exam.yaml` 到自己的运行目录，替换以下路径。引用文件时建议使用绝对路径。

| 字段 | 内容 |
|---|---|
| `shared` | 公共预处理根目录。读取其中的 `preprocess/01_preproc/{seg_db,cor_name.bed,Wpath,spli_reg,conti_path}` 和 `graph_anchor/<chr>/`。 |
| `pairwise` | 同一套预处理和样本产生的方向化配对目录，每个样本一张 `<sample>.tsv`，文件名使用 graph 别名。 |
| `panel` | 可直接提供带表头的样本 TSV，包含且只包含一个 `role=reference`。省略时由 `build_input_panel` 规则生成。 |
| `assembly_fasta_dir` | 自动生成面板时必填。FASTA 文件名为 `cor_name.bed` 第一列对应的 `<assembly>.fa`，需配套 FAI。 |
| `reference_trf` | 参考 TRF 表，支持纯文本或 `.gz`，至少包含 `#chr,start,end,CopyNumber,Motif`，起止采用 BED 坐标。 |
| `reference_fasta` | 参考 FASTA，旁边需要同名 `.fai`。 |
| `reference_mask` | 可选参考屏蔽区 BED。省略或设为 `null` 时自动生成空 BED，不执行参考区域屏蔽。 |
| `sample_masks` | 可选 JSON，结构为 `{队列: {样本别名: [acro_BED, satellite_BED]}}`，相对路径以 JSON 所在目录解析。省略或设为 `null` 时自动生成空屏蔽 BED，不执行样本特异的近端着丝粒和卫星重复屏蔽；若提供 `reference_mask`，参考区域屏蔽仍生效。 |
| `chromosomes` | 本轮染色体列表，例如 `[chr7, chr10]`。 |
| `output` | 矩阵及日志输出目录。 |
| `cohort` | 队列名，须与 mask JSON 的一级键一致。 |
| `batch_size` | 每个重计数任务处理的样本数，批次间可并行。 |

面板的 `sample` 是图别名，`genome` 是图中的基因组名，`haplotype` 是图单倍型编号，`role` 标注 `reference` 或 `sample`，`fasta` 和 `mask` 分别是组装 FASTA 和样本屏蔽 BED，`legacy_sample` 用于兼容旧计数器的文件名。按上面的 Snakemake 命令运行。加 `-n` 预览。作业中断后用同一个配置和 `--rerun-incomplete` 续跑。

## 输出与真实示例

小数据示例的实际输出位于 `/home/jmhan/project/APG/github/test/results/03_TR`。下列路径均相对于配置的 `output`。

| 文件 | 内容 |
|---|---|
| `REF.CN.tsv.gz` | 参考 TR 种子在各样本的 CN 矩阵，小数据示例 1,149 行。 |
| `Other.CN.tsv.gz` | 带参考位置的 Other 候选矩阵，示例 34 行。 |
| `INS.CN.tsv.gz` | 按插入候选归并的矩阵，示例 39 行。 |
| `{REF,Other,INS}.removed.tsv` | 重叠去冗余记录，列为比较坐标框架 `frame`、去除的 `removed_TR`、保留的 `kept_TR` 和相交长度 `overlap_bp`。 |
| `work/{REF,Other,INS}/samples.tsv` | 各类矩阵的逐样本索引，`sample` 为别名，`calls` 是逐样本结果，`mask` 和 `graph` 为该样本的屏蔽区和图覆盖 BED。 |
| `work/recount/logs/batches/` | INS 与 Other 的重计数批次日志。 |

快速查看真实输出：

```bash
cd /home/jmhan/project/APG/github/test/results/03_TR
zcat REF.CN.tsv.gz | head -n 3
zcat Other.CN.tsv.gz | head -n 3
zcat INS.CN.tsv.gz | head -n 3
head -n 3 work/Other/HG00097_1.tsv
```

## CN 矩阵列

| 列 | 含义 |
|---|---|
| `TR_id` | 该行的位点 ID。用作矩阵与逐样本表的连接键。REF ID 保留原调用的标识形式。 |
| `TR_type` | `REF`、`Other` 或 `INS`。 |
| `ref_chrom` | 参考染色体或插入归属染色体。 |
| `ref_start`、`ref_end` | REF/Other 的参考区间，0-based、左闭右开。INS 通常为 `.`。Other 的字段保留目录区间。 |
| `INS_ids` | 归入该 INS 位点的原始插入 ID 列表。 |
| `motif` | 代表重复单元序列。 |
| `motif_source_samples` | 提供 motif 的样本，流程未填充来源时为 `.`。 |
| `anchor_source_sample` | 提供定位用锚点或来源区间的样本。 |
| `source_start`、`source_end` | 来源样本的代表区间，采用样本组装的 0-based、左闭右开坐标。INS 的该区间可用于对照逐样本表。 |
| `CHM13_0` 及后续样本列 | 每个单倍型的 CN。`.` 表示没有可发布的数值，可能因缺失、超限、屏蔽或图覆盖不足。`0` 表示保留的零拷贝数判定。 |

REF、Other 与 INS 分别应用重叠过滤。矩阵可以保留整行 CN 为 `.` 的目录位点。统计实际有样本支持的位点时，可单独检查样本列中是否至少有一个正 CN。

## 逐样本结果

| 类别 | 归一化结果路径 | 示例 |
|---|---|---|
| REF | `work/imported_ref/<sample>.tsv` | `work/imported_ref/HG00097_1.tsv` |
| Other | `work/Other/<sample>.tsv` | `work/Other/HG00097_1.tsv` |
| INS | `work/INS/<sample>.tsv` | `work/INS/HG00097_1.tsv` |

归一化表用于组装矩阵，样本名在文件名中。进一步追踪原始计数可查看 `work/recount/{INS,Other}/<cohort>/<chr>/<sample>.tsv`，例如 `work/recount/INS/HPRC2/chr7/HG00097_1.tsv`。Other 的 CHM13 单独计数表位于 `work/candidates/Other/<chr>/reference.tsv`。

| 归一化列 | 含义 |
|---|---|
| `TR_id` | 位点 ID。 |
| `status` | 拷贝数判定状态。常见值有 `called`、`confirmed_absent`、`iteration_window_exceeds_10kb`。 |
| `CN` | 该样本的拷贝数或缺失值 `.`。 |
| `contig` | 该样本的组装 contig。 |
| `match_start`、`match_end` | 匹配区间，0-based、左闭右开。结合 `status` 判断是否为有效 TR 调用。 |
| `window_start`、`window_end` | 定位和计数时的样本窗口，归一化表中采用 BED 坐标。未知时为 `.`。 |

原始重计数表额外记录 `unified_motif`（统一 motif）、`anchor_budget_bp`（定位搜索预算）、`left_node/right_node`（graph 锚点）、`legacy_called_start/end`（旧计数器的 1-based 闭区间）和 `forward_CN/reverse_CN`（两个方向的候选计数）。INS 还可记录 `raw_CN` 和 `matched_source_TR_nodes`，Other 的 `called_motifs` 保存匹配到的 motif。

不提供样本屏蔽 JSON 时，设置 `sample_masks: null` 或删除该字段即可。内部兼容文件生成在 `output/work/unmasked_samples.json` 和 `unmasked_samples.bed`，无需用户准备。若通过 `panel` 提供已有面板，矩阵组装仍使用面板 `mask` 列中的 BED。

`reference_mask` 也可省略或设为 `null`，流程会生成 `output/work/unmasked_reference.bed`。两个屏蔽字段均为 `null` 时，跳过这两类区域屏蔽，其他过滤保持不变。
