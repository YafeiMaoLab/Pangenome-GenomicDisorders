import polars as pl
import subprocess
import shlex
from collections import defaultdict
import argparse


parser = argparse.ArgumentParser(description='Integrate the paths')
parser.add_argument('--init', help='init region')
parser.add_argument('--vcf', help='variants')
parser.add_argument('--CHR', help='chromosome name')
parser.add_argument('--sex-chromosomes', nargs='*', default=['chrX'], help='Chromosomes using the existing sample-count outlier filter')

args = parser.parse_args()

init_file=args.init #"/home/jmhan/project/HPRC_v2/run_decom/run/02_index_construction/bub/chr1/WGS_bubble_APG.txt"
vcf_file=args.vcf ##~/project/HPRC_v2/run_decom/run/01_preproc/spli_vcf/chr1/tem.end.150
CHR=args.CHR

df = pl.read_csv(
    "al.ID",
    separator="\t",
    has_header=False
)



init_border = pl.read_csv(
    init_file,
    separator="\t",
    has_header=False
)

init_border = init_border.with_columns(
    new_region = pl.concat_str(
        pl.col("column_1"),
        pl.lit(":"),
        pl.col("column_2"),
        pl.lit("-"),
        pl.col("column_3")
    )
)




df.columns = ["idx", "region", "sample"]
if CHR in args.sex_chromosomes:
    cnt_df = df.group_by("sample").agg(pl.count().alias("row_count"))
    q1 = cnt_df["row_count"].quantile(0.25)
    q3 = cnt_df["row_count"].quantile(0.75)
    iqr = q3 - q1
    lower_bound = q1 - 100 * iqr
    true_outliers = cnt_df.filter(pl.col("row_count") < lower_bound)
    normal_df = cnt_df.filter(pl.col("row_count") >= lower_bound)
    SAM_AL_spe=normal_df['sample']
    df = df.filter(pl.col("sample").is_in(SAM_AL_spe))


SAM_AL=len(set(df['sample']))
# 统计每个区域唯一样本数
stat_df = df.group_by("region").agg(
    total_records = pl.count(),
    unique_sample_n = pl.col("sample").n_unique()
)

# 精准筛选：刚好覆盖全部 466 个样本的区域
full_cover_df = stat_df.filter(pl.col("unique_sample_n") > SAM_AL-5)
full_cover_df = full_cover_df.with_columns(
    # 按 : 切成两段
    part1 = pl.col("region").str.split_exact(":", 1).struct[0],
    pos_str = pl.col("region").str.split_exact(":", 1).struct[1]
).with_columns(
    # 后半段按 - 切起始、终止坐标并转数值
    start = pl.col("pos_str").str.split_exact("-", 1).struct[0].cast(pl.Int64),
    end   = pl.col("pos_str").str.split_exact("-", 1).struct[1].cast(pl.Int64)
).drop("pos_str")

merge_df = full_cover_df.join(
    init_border,
    left_on="region",
    right_on="new_region",
    how="left"
)


missing = merge_df.filter(
    pl.col("column_4").is_null() | pl.col("column_5").is_null()
)
if missing.height:
    raise ValueError(
        f"{missing.height}/{merge_df.height} regions have no reference coordinates "
        f"in {init_file}; regenerate refine_bubble_coordinates before retrying. "
        f"Examples: {missing['region'].head(3).to_list()}"
    )

merge_df.select("part1", "column_4", "column_5","region").write_csv(
    "x",
    separator="\t",
    include_header=False
)


print(full_cover_df)


# 定义你的输入文件路径（如果需要动态传入的话）
x_file = "x"

# 组合成完整的 Shell 命令
cmd = f"bedtools coverage -a {x_file} -b {shlex.quote(vcf_file)} | awk '$8==0' | cut -f4 > del.sim.reg"
subprocess.run(["/bin/bash", "-o", "pipefail", "-c", cmd], check=True)
delreg = pl.read_csv(
    "del.sim.reg",
    separator="\t",
    has_header=False,
    schema={"column_1": pl.String},
    raise_if_empty=False
)

keep_reg = delreg["column_1"]
df_res = df.filter(~pl.col("region").is_in(keep_reg))


####整合path.txt  path.txt文件过于大了 最好不要并行！
out_lines = []


sample_line_cache = dict()
grouped = df_res.group_by("sample")
for sample_tuple, sub_df in grouped:
    sample_name = sample_tuple[0]
    print(sample_name)
    txt_path = f"./{sample_name}/path.txt"
    try:
        # 只读当前样本的path.txt，用完就不再常驻内存
        with open(txt_path, "r", encoding="utf-8") as f:
            file_lines = [line.rstrip("\n") for line in f.readlines()]
    except Exception as e:
        print(f"跳过 {sample_name}，读取失败: {e}")
        continue
    # 清洗本组idx：去空格转数字
    idx_series = sub_df["idx"].str.replace(r"^\s+|\s+$", "")
    idx_int_list = idx_series.cast(pl.Int64).to_list()
    for line_no in idx_int_list:
        pos = line_no - 1
        if 0 <= pos < len(file_lines):
            out_lines.append(file_lines[pos])

output_path = args.CHR+"_pathin.path"

with open(output_path, "w", encoding="utf-8") as f:
    # 使用 "\n".join() 一次性写入，或者逐行写入
    f.write("\n".join(out_lines) + "\n")

print(f"已成功保存到: {output_path}")