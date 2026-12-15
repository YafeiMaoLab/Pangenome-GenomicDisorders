# BUB pipeline v2

从共享泛基因组预处理结果运行主 BUB、refine、DUP 处理、chain250 block、
三个 index 计算及 main/refine 结果合并。此目录为独立运行代码，不包含真实
队列的大图、已计算结果或本机缓存。

## 文件结构

| 路径 | 内容 |
| --- | --- |
| `Snakefile`、`rules/` | 主入口和各阶段规则 |
| `scripts/` | 配置适配、图处理及 index 汇总 |
| `vendor/` | 原分析算法；运行必需，不能删 |
| `bub.config.yaml` | 共享预处理输入模板和 20 单倍型示例 |
| `environment.yaml` | Conda 依赖 |
| `docs/` | prepared 模式字段说明、旧代码来源记录 |

## 1. 安装

```bash
conda env create -f environment.yaml
conda activate bub-pipeline
```

另行安装 `gfabase` 并加入 PATH。Python、Rscript、bedtools、bcftools 等
由环境提供；源码入口和规则没有写死个人数据路径。

## 2. 接入已完成的共享预处理（推荐）

先使用 `00_Pan-Preprocessing` 的 `bubble_inputs` 目标完成公共预处理。
共享目录必须包含 `graph_preprocess.json` 和 `preprocess/raw_config.json`，
以及 W 路径、参考节点坐标、窗口、`al.can.pos.ori`、逐染色体 VCF。

将 [shared 示例配置](bub.config.yaml) 复制到运行目录。按实际项目修改以下字段：

```yaml
input_mode: shared
shared_preprocess: results/shared_preprocessing
preprocessing_ok: preprocessing.OK
dataset: my_cohort
output_dir: results/00_bub
inputs:
  centromeres: null
```

所有相对路径以配置 YAML 所在目录为基准。`preprocessing.OK` 必须由上游
确认完成后提供；缺失时立即停止，存在时仍会检查各数据文件。若不使用完成
标记，可从配置中删除 `preprocessing_ok`。

样本与染色体记录自动从共享元数据读取，不需要再提供两张 TSV。参考与图
也自动继承；原图必须仍然存在。如果图移动，可显式覆盖：

```yaml
inputs:
  graph_gfa: data/graph.gfa
  centromeres: null
```

也可以用匹配的 `graph_gfab` 替代 `graph_gfa`，二者不能同时设置。
GFAB 复用时不得与预处理所用图不一致。新分析输出目录应与共享预处理目录分开。

## 3. 参数

```yaml
parameters:
  low_support: 0.01
  high_support: 0.05
  path_merge: 1000
  block_size: 1000
  block_algorithm: chain250
  max_chain_span: 250
  bubble_refine_c: 1
  high_frequency_p: 1
threads:
  paths: 1
  filter: 1
  downstream: 1
  refine: 1
  blocks: 1
```

- `low_support`：main/refine 的 L 边过滤与片段拆分支持阈值。
- `high_support`：main/refine 的 small/large 路径扩展筛选及 block 支持阈值。
- 实际整数阈值 = `floor(比例 × 样本表总行数)`，包含参考，不设最小值1。
  21行得到0/1，464行得到4/23。不是乘窗口路径数，也不是乘个体数。
- 记录在 `effective_config.json` 的 `support_scaling` 中；index 分母单独
  默认按样本表行数计算。覆盖 index 分母不会改变支持阈值的样本数。
- L 过滤保持 `count > threshold` 才保留；阈值0仍删除零支持边。
  split 阈值0不做低支持离群排除。其余步骤保留各自原比较符号。
- `path_merge` 是路径聚类/连续不匹配长度参数；必须等于 `block_size`。
  `max_chain_span` 是最大端点链跨度，默认250 bp。
- `bubble_refine_c` 和 `high_frequency_p` 是 worker 参数，不是支持频率。
  所有模板默认 worker/线程均为1。若希望整个流程一次只执行一个任务，用 `--cores 1`。
- shared 模式直接复用现有窗口；修改窗口大小需要回到预处理重新生成。
- 旧的分阶段整数频率参数仍兼容，不能与比例展开后的值冲突。

## 4. 检查并运行

在你自己的运行目录执行，替换下面的 pipeline 路径：

```bash
python /path/to/pipeline_v2/scripts/check_inputs.py --config bub.config.yaml

# 只预演
snakemake -s /path/to/pipeline_v2/Snakefile \
  --configfile bub.config.yaml --cores 1 --resources loadW=1 -n

# 正式运行
snakemake -s /path/to/pipeline_v2/Snakefile \
  --configfile bub.config.yaml --cores 1 --resources loadW=1 \
  --rerun-incomplete --keep-going
```

`refine.enabled: true` 时包含 refine。共享模式不重跑公共预处理，
若只提供 GFA 则在 BUB 工作目录构建 GFAB。

## 5. 输出

以下路径相对配置中的 `output_dir`：

| 路径 | 内容 |
| --- | --- |
| `work/` | 输入适配、图索引、主 BUB 与 refine 中间结果 |
| `blocks/{main,refine}/` | block 和窗口汇总 |
| `indices/indices.main.tsv`、`indices.refine.tsv` | 分支 index |
| `indices/indices.tsv` | 合并前 index 表 |
| `indices/<dataset>.complex` | 最终合并复杂区域 |
| `indices/report.json` | 完成状态及统计 |
| `logs/` | 各阶段日志 |

`done.OK` 本身不证明结果符合预期，还需检查 report、issues 及未完成窗口。
修改输入或分析参数后使用新输出目录，避免混用已有缓存。

## 6. 已实际运行的 HPRC2 20hap 示例

配置：[bub.config.yaml](bub.config.yaml)。
数据包含20个样本单倍型和1个CHM13参考，分析chr7、chr10各前约1.5 Mb。
不是原464行样本的chr10前25 Mb示例。边界节点完整保留，因此现有窗口覆盖到
chr7的1,500,093和chr10的1,500,135；每条染色体均有3,001个输入窗口。

### 输入要求及上游输出

假设你自己的运行目录里已经有：

```text
run_dir/
├── preprocessing.OK
└── results/hprc2_chr7_chr10_haplotypes20/
    ├── graph_preprocess.json
    └── preprocess/
        ├── raw_config.json
        └── 01_preproc/
            ├── cor_name.bed
            ├── cor_window.bed
            ├── Wpath/<sample>/temp
            ├── Wpath/<sample>/<w_name>_<chrom>.W
            ├── spli_reg/<chrom>.posCHM.txt
            ├── conti_path/al.can.pos.ori
            └── spli_vcf/<chrom>/<chrom>.vcf
```

要求：样本、参考名称、图、VCF和预处理必须来自同一数据集；不能将不同图的
节点ID或不同坐标系混合使用。`raw_config.json` 中登记的原图必须仍可访问。
`preprocessing.OK` 是上游确认成功的标记，不能仅为跳过检查而创建。
共享模式不会重新生成窗口、样本W或逐染色体VCF。

### 从准备配置到正式运行

激活已安装的 `bub-pipeline` 环境，并确认 `gfabase` 在 PATH 中。
下面用环境变量表示代码目录和你自己的运行目录，均替换为实际路径：

```bash
BUB_PIPELINE=/path/to/pipeline_v2
BUB_RUN=/path/to/run_dir

cp "$BUB_PIPELINE/bub.config.yaml" "$BUB_RUN/bub.config.yaml"
cd "$BUB_RUN"

# 检查输入
python "$BUB_PIPELINE/scripts/check_inputs.py" --config bub.config.yaml

# 检查任务依赖
snakemake -s "$BUB_PIPELINE/Snakefile" --configfile bub.config.yaml \
  --cores 1 --resources loadW=1 -n

# 正式运行；失败后同一命令可继续
snakemake -s "$BUB_PIPELINE/Snakefile" --configfile bub.config.yaml \
  --cores 1 --resources loadW=1 --rerun-incomplete --keep-going \
  > bub.run.log 2>&1
```

这套配置保持所有BUB worker和线程为1，开启refine；设置：

```yaml
parameters:
  low_support: 0.01
  high_support: 0.05
  path_merge: 1000
  block_size: 1000
  block_algorithm: chain250
  max_chain_span: 250
  bubble_refine_c: 1
  high_frequency_p: 1
```

21条样本记录解析为low=0、high=1。`index.sample_denominator: null` 自动使用
21；换队列时随样本记录数自动变化，不需要手工修改分母。比例不是直接传给
底层算法，而是在配置加载时转换成整数。零阈值及比较符号的含义见第3节。

### 实际结果文件与核查方式

本示例配置的结果目录为 `results/00_bub/`：

```text
results/00_bub/
├── effective_config.json
├── indices/
│   ├── HPRC2_chr7_chr10_haplotypes20.complex
│   ├── indices.tsv
│   ├── indices.main.tsv
│   ├── indices.refine.tsv
│   ├── qualifying_windows.tsv
│   ├── input_completion.tsv
│   ├── pending_windows.tsv
│   └── report.json
├── blocks/{main,refine}/{chr7,chr10}/
│   ├── summ.txt
│   ├── regions.tsv
│   ├── issues.tsv
│   └── manifest.json
├── logs/
└── work/
```

- `.complex`：三列染色体、扩展起点、扩展终点，主BUB与refine合并后的候选复杂区域。
  坐标沿用原流程的参考坐标，不额外转换；不要自行假设它与所有外部BED的起点约定相同。
- `indices.tsv`：每行一个窗口。三个 index 在同一张表中，列名分别为
  `blocks`（block 数）、`sample_ratio`（`sample_count / denominator`）和
  `length_ratio`（长度保留比例）。`status` 为完成状态，`qualifies=1` 表示入选。
- `effective_config.json`：实际输入、各阶段整数阈值和 `support_scaling` 换算记录。
- `report.json`、`input_completion.tsv`：总完成情况和分支完成情况。
- `pending_windows.tsv`、各分支 `issues.tsv`：缺失窗口和异常记录。
- `work/`、`blocks/`：用于追踪图、路径、DUP和block细节；不建议提交到代码仓库。

现有最终候选规则保持原口径：窗口状态为complete，且满足block数≥5、样本比例
≤0.95、长度保留比例≤0.95中的任意一项。这里的block数≥5是最终复杂候选筛选
标准，区别于构建block时由 `high_support` 换算得到的支持阈值。

本轮 main chr7 完成 285 个窗口，chr10 完成 213 个窗口。
共 498 个窗口，全部为 `complete`，未完成窗口和未解决候选均为 0。
其中 35 个窗口入选，合并得到 7 个区间，总跨度 41,101 bp。
两条染色体的 refine 状态均为 `no_input_regions`。

示例输出来自本轮实际运行：

- [example.indices.tsv](docs/example.indices.tsv) 是完整的逐窗口 index 表。
- [example.complex](docs/example.complex) 是最终合并区间，内容如下：

```text
chr7	1	5011
chr7	1006997	1018024
chr7	1297278	1305009
chr7	1380448	1383642
chr10	1	6049
chr10	468490	472965
chr10	1235987	1239603
```

这些是本次输入、参数和软件环境下的观察结果，不是生物学真值，也不要求换数据
后得到相同数量的候选区域。独立复核逐窗口筛选及区间合并后，坐标集合与最终
文件一致；28项代码测试及完整DAG dry-run亦已通过。

本机已完成结果的位置为：
`/home/jmhan/project/APG/github/test/results/00_bub/indices/HPRC2_chr7_chr10_haplotypes20.complex`。
该路径仅用于本机定位，不作为配置或源码中的固定输入。
