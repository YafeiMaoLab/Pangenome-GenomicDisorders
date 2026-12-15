> 此文说明已有预处理文件的兼容接入模式。原始 GFA/VCF 完整入口见 [README.md](README.md)。

# BUB：可替换数据的 Snakemake 流程

整个目录可以单独复制给其他人。只修改 `config.yaml`、`samples.tsv` 和 `chromosomes.tsv`；规则及分析脚本无需修改。包内包含实际使用的脚本，不读取原作者的历史工作目录。

当前输入层级是**已有预处理结果**。流程从 GFA/GFAB、窗口、候选映射、参考节点映射、样本 W 路径和分染色体 VCF 开始；此模式复用已有文件；需要自动生成这些文件时使用README.md中的raw模式。所有输入必须属于同一张图和同一参考坐标系。

## 1. 安装环境

```bash
conda env create -f environment.yaml
conda activate bub-pipeline
```

另外安装 `gfabase` 并加入 `PATH`，或在配置的 `execution.gfabase` 中填写安装位置。本包实际测试使用 gfabase 0.6.0、Snakemake 7.32.4。环境文件列出了依赖；本次没有重新创建 Conda 环境测试求解，而是在已有环境中执行了实际流程。

底层脚本会调用 `python`、`gfabase`、`bedtools` 和 `Rscript`。Python 和 R 使用配置的可执行程序直接调用；配置 gfabase 绝对路径时，其所在目录会加入子进程 PATH，供原 helper 调用。gfabase 的文件名应保留为 gfabase。

## 2. 填写三份文件

按下文的 YAML 示例创建 `config.yaml`。

按下文的字段说明创建 `samples.tsv` 和 `chromosomes.tsv`，填写自己的输入文件路径。

YAML 中的相对路径以 **YAML 所在目录** 为基准；TSV 内的相对路径以 **该 TSV 所在目录** 为基准，和执行命令时的工作目录无关。

### config.yaml

首先替换这些内容：

```yaml
dataset: cohort_B
output_dir: results/cohort_B
reference:
  name: ReferenceB
  haplotype: 1
inputs:
  graph_gfa: data/graph.gfa
  graph_gfab: null
  samples: samples.tsv
  chromosomes: chromosomes.tsv
  windows: data/windows.bed
  candidates: data/al.can.pos.ori
  centromeres: data/centromeres.bed
```

`graph_gfa` 和 `graph_gfab` 只填写一个；已有 GFAB 时可直接使用。`centromeres: null` 明确表示不屏蔽着丝粒。数据集名只用于命名输出，不触发 APG/HPRC/CN1 特例。

### samples.tsv

一行对应一条参与分析的样本/单倍型路径，包含且仅包含一行 `reference`。同一个体的两个单倍型使用两个不同 `sample`。

| 列 | 内容 |
| --- | --- |
| `sample` | 唯一样本路径 ID，用于工作目录和追溯 |
| `individual` | 个体名，可选；缺省等于 sample |
| `role` | `reference` 或 `sample` |
| `w_name` | 输入适配层的唯一 W 文件名前缀；不负责修改图中的样本名 |
| `regions` | 该样本已有的参考映射区域表（旧 Wpath/temp） |
| `w_path` | 该样本的 W 文件路径模板，必须包含 `{chrom}` |

样本数量和样本比例分母默认从此表统计，**包含 reference 行**，不会沿用453/464/452。历史口径需要不同分母时，显式设置 `index.sample_denominator`。

### chromosomes.tsv

| 列 | 内容 |
| --- | --- |
| `chrom` | 参考图中的染色体/contig 名 |
| `ref_nodes` | 对应参考节点坐标映射表（旧 posCHM.txt） |
| `vcf` | 对应染色体的未压缩 VCF |

只处理表中列出的染色体，并按表中顺序输出。不会强制 chr1–22，也不会自动排除 X/Y/M。样本 W 路径里的 `{chrom}` 用此列替换。

## 3. 输入文件格式

以下是原分析脚本的接口要求，替换数据时仍需满足。

| 输入 | 结构与约定 |
| --- | --- |
| GFA/GFAB | 数字节点 ID；具备原脚本所需的参考路径及 SN/SO 等坐标标签；参考路径命名为 `reference.name#haplotype#chrom` |
| windows | 无表头 BED，至少三列；第一列可为 `chrom` 或完整 `reference#haplotype#chrom`，适配层统一成完整路径名 |
| candidates | 无表头九列：`chr,start,end,sam_name,prefix,contig_rev,path_rev,z,f`；即原 `al.can.pos.ori`，第一列为 chromosomes.tsv 中的 chrom |
| ref_nodes | 无表头至少五列：`chrom,start,end,node_id,orientation`，与原 posCHM.txt 一致 |
| W 文件 | 已按参考染色体分组的 GFA W 记录，七列：`W,genome,haplotype,sequence,start,end,walk` |
| regions | 无表头四列：`reference#hap#chrom,start,end,genome@hap@sequence@start@end`，即原 Wpath/temp |
| VCF | 每条参考染色体一个未压缩文件，CHROM 为本地 chrom 名；沿用原流程提取最大 REF/ALT 长度≥150 的记录 |
| centromeres | 无表头 BED；每条选中染色体恰好一个区间，名称可为 chrom 或完整参考路径；省略整个文件时用 null |

保留原脚本的坐标约定，不自动加减1。样本、染色体和参考 ID 使用字母、数字、点、下划线或连字符；图中的 `#`/`@` 分隔结构按上表提供。输入可以放在任意目录；包目录和输出目录目前要求不含空白字符，以兼容旧 shell 接口。

## 4. 检查及运行

下面从包目录执行；也可以把 `-s` 和配置路径改成绝对路径后在其他目录执行。

```bash
python scripts/check_inputs.py --config config.yaml
python scripts/check_environment.py --config config.yaml

# 查看所有将运行的任务
snakemake -s Snakefile --configfile config.yaml --cores 32 -n -p

# 正式执行
snakemake -s Snakefile --configfile config.yaml --cores 32 \
  --rerun-incomplete --keep-going
```

更换数据、参考、染色体或分析参数时使用新的 `output_dir`。适配层记录输入文件路径、大小和修改时间，检测到变化会拒绝混用旧缓存；该检查不对大图逐字节计算哈希。调整线程数可以继续使用原输出目录。续跑使用相同命令，不使用 `--forceall`。

`check_inputs.py` 验证清单、路径、窗口及着丝粒布局，不验证整张图的生物学一致性；图与映射是否匹配仍由实际分析步骤检查。

## 5. 流程与输出

```text
配置 + 样本/染色体表
  → 输入检查及路径适配（原始输入只读）
  → 初始 BUB → 坐标细化 → GFA → 各样本路径
  → 路径整合 → 分解/过滤 → 小窗口 STA.END + 大窗口 lar.STA
  → 非重复路径过滤 → dup处理/过滤
  → block / chain250 → 每窗口三个 index

各样本路径的 PATH ERROR 日志
  → ERROR.AL → refine重提取/扩展 → 同样的路径及dup处理 → block/index

main + refine的每窗口index
  → 原筛选条件 → 真实扩展坐标合并 → 扣着丝粒 → 最终complex
```

`refine.enabled: false` 可以只运行 main。refine 是 ERROR.AL 分支；没有目标时产生合法空结果，仍记录状态。

输出均位于配置的 `output_dir`：

| 路径 | 内容 |
| --- | --- |
| `effective_config.json` | 实际参考、样本、染色体、参数和绝对输入路径 |
| `work/01_preproc/` | 适配后的输入布局；大文件以符号链接接入 |
| `work/02_index_construction/bub/` | 主 BUB 中间结果 |
| `work/02_index_construction/bub_refine/` | ERROR.AL refine 中间结果 |
| `blocks/{main,refine}/{chrom}/` | summary、真实窗口坐标、manifest 和问题清单 |
| `indices/indices.tsv` | main/refine 的每窗口三个 index 及来源 |
| `indices/indices.main.tsv`、`indices.refine.tsv` | 各分支独立 index；关闭 refine 时无 refine 表 |
| `indices/qualifying_windows.tsv` | 合并前入选窗口及真实坐标 |
| `indices/{dataset}.complex` | 合并后的三列 BED |
| `indices/report.json` | 计数、分母、筛选口径及输入计划 |
| `logs/blocks/` | block/chain 日志 |

三个 index：summary 第2列为 block，第6列/样本分母为样本比例，第7列为长度比例。沿用原筛选：第3列为 `complete`，并满足 **block≥5 或样本比例≤0.95 或长度比例≤0.95**。使用真实扩展坐标合并 main/refine 的重叠或首尾相接区间，扣除着丝粒后再次合并。不把不同窗口的三个极值拼成一条记录。

## 6. 保留的算法与参数

分析脚本随包放在 `vendor/` 和 `scripts/`。核心脚本沿用原实现；配置层移除了机器路径、固定队列、固定染色体和固定样本分母，并补齐无目标/全过滤空分支的合法输入输出。非空分支仍调用原分析步骤。可核对来源和文件哈希的记录为 `provenance.json`。

- `parameters.block_algorithm: chain250` 使用原 chain250 实现；`legacy` 使用原普通 block 实现。不要把 block_size 改成250来代替 max_chain_span。
- `main_edge_frequency`、`main_small_frequency`、`main_split_frequency`、`main_large_frequency` 和 refine 对应参数分开配置；不会把所有 `--f` 混成一个参数。
- `path_merge` 必须等于 `block_size`，默认1000；`block_frequency` 默认23。样本数改变时需由使用者确认频率阈值，流程不猜测新的阈值。
- 原 chr12 bucket 特例改为 `bucket_chromosomes` 显式列表，默认不启用；原 chr16/chr22 专用候选文件不再隐式覆盖输入。
- 原 chrX 样本计数异常值过滤通过 `sex_chromosomes` 指定适用染色体，默认 `[chrX]` 保留原行为；改名时更新此列表，`[]` 明确关闭。过滤公式不变。
- 原小/大窗口脚本中的随机选择与现有特殊处理保持原样，未新增随机种子或更换聚类算法。
- 此包保留正常构建脚本版本。原记录中 not_in_merged 分片和旧 cor.map 的历史专项修复没有自动插入正常 DAG；需要复现专项回补时使用上级目录保留的历史工作流。正常脚本仍含原记录中已知的 not_in_merged 分片行为，不能用本包的打包验证替代大 parent 的缺窗审计。

## 7. 历史验证记录

已实际完成两套微型数据：`DemoRef#0#scaffold_A` 和 `RefBeta#1#unit_42`。第二套把整个包复制到其他目录后运行，完整37个任务成功，生成三个 index 和 main/refine 合并结果。测试覆盖无目标 refine 分支；非空 refine、大 parent 和全队列规模尚未做端到端数值验证。普通 legacy block 也已在再次迁移后的完整24任务流程中运行，覆盖关闭 refine、配置特殊染色体及无着丝粒屏蔽；无大变异的空结果数据也实际跑通37个任务。

详细验证记录见 `validation/`。
