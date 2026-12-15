# SD discovery 的 similarity 阶段

inter_seg.smk 取自用户指定的 SD 方法目录。method.md 保留原方法说明。三处评分规则均通过 kmer_db_dir 读取已有 inter_seg_kmer.pkl。HPRC2 配置应指向本项目的 resources/kmer/HPRC2，script_dir 指向 HPRC2 的 complex_decom。VCF 和 gfabase 路径可配置。原算法及评分阈值沿用源文件。

阶段顺序为 inter_seg → 02.inter_sim 候选筛选 → 03–06 REF → 07 ITER → 08 DUP → 09 STA → 矩阵。02 直接读取 inter_seg/{chr}/reg.simout 和 chm13.sim。07 ITER 读取同目录的 sim_n.out。原有 acrocentric 区域过滤仍按配置执行。inter_seg 同时依赖 BUB 上游的 spli_win、样本窗口映射等文件。两窗口的裁剪 GFA 和 VCF 只是其中一部分输入。

本次通过 Snakemake 规则解析。chr7 + chr10 示例仍从 09 之后启动。两窗口从 similarity 到 SD 发现的全流程尚未跑通。

## 从总 Snakefile 启动

在 discovery.enabled 为 true 的配置中，加上 discovery.similarity：

```json
{
  "enabled": true,
  "script_dir": "/home/jmhan/project/HPRC_v2/run_decom/complex_decom",
  "gfabase": "/home/jmhan/pangenome/software/gfabase"
}
```

HPRC/HPRC2 不填 kmer_db_dir 时，默认使用本项目 resources/kmer/HPRC2 的现有库。其他队列须指定各自的现有库。参考评分和样本评分使用同一个库。总入口会先调度 similarity，成功后才调度 discovery 的 02–09。日志在 outdir/logs/similarity.log。

discovery.config.candi_dir 必须是已经准备好 BUB 窗口、样本映射和锚点的**可写工作目录**。此目录同时是 similarity 中间结果和分数表的写入位置。请为新数据使用独立工作目录。启用总入口不会自动用 GFA/VCF 生成 BUB 上游输入。总 dry-run 展示父规则的顺序，完整的子 DAG 检查须对生成的 outdir/similarity_work/config.json 使用 inter_seg.smk 单独 dry-run。

现有双窗口示例仍从 09 接续。其两窗口 BUB 上游制备尚未接好，不能只改 enabled 就从头运行。
