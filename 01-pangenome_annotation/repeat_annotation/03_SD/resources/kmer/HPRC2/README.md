# HPRC2 similarity 的现有 k-mer 库

本目录的 inter_seg_kmer.pkl 链接到 HPRC2 原生产库。沿用同一份库，保留原节点和参考体系。

HPRC2 的上游 similarity 脚本 sim_correct_s2k_db_n.py 和 sim_correct_s2k_db_refine.py 接受 --d1；如从本项目引用该库，传入本目录，路径末尾需要 /。脚本需要原 similarity 工作目录中的其他输入，不能只凭数据库运行。

当前 SD workflow 的可选发现入口由 workflow/scripts/driver.py 按 02、03、04、05、06、07 ITER、08 DUP、09 调度。02 读取上游已经生成的 reg.simout、chm13.sim 和 cor_window.bed。双窗口示例从 09 输出接续，因此运行它时不会读取此 k-mer 库。两窗口尚未生成并验证从 similarity 到 SD 发现所需的一套上游输入。

原生产库位于 /home/jmhan/project/HPRC_v2/run_decom/complex_decom/index_construction/scripts/seg_homo/DB/inter_seg_kmer.pkl。
