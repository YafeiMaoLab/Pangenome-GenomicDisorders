import numpy as np
import pandas as pd
import argparse
from concurrent.futures import ProcessPoolExecutor
parser = argparse.ArgumentParser(description='The bubble paths')
parser.add_argument('--chr', help='CHR')
parser.add_argument('--bub', help='WGS_bub')
parser.add_argument('--can', help='conti_al')
parser.add_argument('--c', help='cores')

args = parser.parse_args()



CHR=args.chr
n_cores=int(args.c)
conti_al=args.can
bub=args.bub



def check_lef_rig(df,start,end):
    left_idx = df.query(f"start < {start}").groupby('prefix')['end'].idxmax()
    right_idx = df.query(f"end > {end}").groupby('prefix')['start'].idxmin()
    idx_df = pd.concat([left_idx, right_idx], axis=1, keys=['left_idx', 'right_idx'])
    idx_df_filter =idx_df.dropna().query("left_idx != right_idx")
    if len(idx_df_filter)==0:
        return [start,end]
    left_keys = idx_df_filter['left_idx'].astype(int)
    right_keys = idx_df_filter['right_idx'].astype(int)
    result = pd.DataFrame({
        'left_end': df.loc[left_keys, 'end'].values,
        'right_start': df.loc[right_keys, 'start'].values
    }, index=idx_df_filter.index)
    result['n_s']=start
    result['n_e']=end
    result["min_val"] = result[["n_s", "left_end"]].min(axis=1)
    result["max_val"] = result[["n_e", "right_start"]].max(axis=1)
    return [min(result['min_val']),max(result['max_val'])]



conti_pathinit = pd.read_csv(conti_al, sep='\t', header=None)
conti_pathinit.columns=['chr','start','end','sam_name','prefix','contig_rev','path_rev','z','f']
WGS_bub = pd.read_csv(bub, sep='\t', header=None)
print(CHR)
conti_path=conti_pathinit[conti_pathinit['chr']==CHR]
idx = conti_path.index[conti_path["contig_rev"] != conti_path["path_rev"]]
inv_df = conti_path.loc[idx].copy()
inv_df["group"] = (pd.Series(idx).diff() != 1).cumsum().values
g = inv_df.groupby("group").agg(
    min_i=("start", lambda x: x.index.min()),
    max_i=("end", lambda x: x.index.max()),
    inv_start=("start", "min"),
    inv_end=("end", "max"),
)
res = pd.DataFrame(
    {
        "prefix": conti_path.loc[g["min_i"], "prefix"].values,
        "inv_start": g["inv_start"].values,
        "inv_end": g["inv_end"].values,
    },
    index=g["min_i"],
)
res = res.sort_values("inv_start")
group_id = (res["inv_start"] > res["inv_end"].shift().cummax()).cumsum()
merged_res = res.groupby(group_id).agg(
    inv_start=("inv_start", "min"),
    inv_end=("inv_end", "max"),
    prefixes=("prefix", lambda x: list(set(x))),
)
conti_path_n=conti_path[conti_path["contig_rev"] == conti_path["path_rev"]]
alinv=[]
for index,row in merged_res.iterrows():
    s=row['inv_start']
    e=row['inv_end']
    alinv.append(check_lef_rig(conti_path_n,s,e))

alinv.sort()
if alinv!=[]:
    res = [alinv[0]]
    for start, end in alinv[1:]:
        if start <= res[-1][1]:
            res[-1][1] = max(res[-1][1], end)
        else:
            res.append([start, end])
else:
    res=[]

print(res)



if res!=[]:
    starts, ends = WGS_bub[1].values[:, None], WGS_bub[2].values[:, None]
    res_s, res_e = np.array(res).T
    mask = ((starts <= res_e) & (ends >= res_s)).any(axis=1)
    WGS_bub.loc[mask, 5] = "extend"



is_extend = WGS_bub[5] == 'extend'

group_id = (is_extend != is_extend.shift()).cumsum()
WGS_bub['group'] = group_id.where(is_extend)


g_bounds = WGS_bub.groupby("group").agg({3: "min", 4: "max"})
g_min, g_max = g_bounds[3].values, g_bounds[4].values
contained = (WGS_bub[1].values[:, None] >= g_min) & (
    WGS_bub[2].values[:, None] <= g_max
)
WGS_bub.loc[contained.any(axis=1), 5] = "extend"

is_ext = WGS_bub[5] == "extend"

WGS_bub["new_group"] = (
    (~is_ext) | (is_ext & ~is_ext.shift(fill_value=False))
).cumsum()

al_dict={}
group_summary = WGS_bub.groupby("new_group").agg({1: "min", 2: "max"})

def process_chunk(df_chunk, conti_path):
    return df_chunk.apply(lambda r: check_lef_rig(conti_path, r[1], r[2]), axis=1, result_type='expand')


chunks = np.array_split(group_summary, n_cores)

with ProcessPoolExecutor(max_workers=n_cores) as executor:
    results = executor.map(process_chunk, chunks, [conti_path]*n_cores)


group_summary[['ex_left', 'ex_right']] = pd.concat(results)



df = group_summary[(group_summary["ex_left"] != group_summary[1]) | (group_summary["ex_right"] != group_summary[2])].sort_values(["ex_left", "ex_right"])

df["merge_id"] = (df["ex_left"] > df["ex_right"].shift().cummax()).cumsum()

mapping = df.reset_index().groupby("merge_id")["new_group"].min()
group_map = df["merge_id"].map(mapping)
WGS_bub["new_group"] = WGS_bub["new_group"].map(group_map).fillna(WGS_bub["new_group"])
group_summary = WGS_bub.groupby("new_group").agg({0: "first", 1: "min", 2: "max"})
print(group_summary[group_summary[2]-group_summary[1]>500000])
group_summary.to_csv("WGS_bubble_APG_add.txt", sep="\t", index=False, header=False)   
