import argparse
import re
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

parser = argparse.ArgumentParser(description='Filter the paths')
parser.add_argument('--i', help='seg')
parser.add_argument('--f', help='filter parameter')
parser.add_argument('--t', help='processes')
parser.add_argument('--p', help='Path of W')
parser.add_argument('--g', help='Path of GFA')

args = parser.parse_args()


def para_iden(seg):
    print(seg)
    region=seg
    paths = []
    with open(args.p+seg+".path.dou.bef", 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            # 过滤出路径行
            if line and (line[0].isdigit() or line[0] in ('P', 'W')):
                parts = line.strip().split()
                if parts:
                    paths.append(parts[2])
    edge_counts = defaultdict(int)
    for path_str in paths:
        nodes = re.findall(r'\d+', path_str)
        for i in range(len(nodes) - 1):
            n1 = nodes[i]
            n2 = nodes[i+1]
            if n1 < n2:
                edge_counts[(n1, n2)] += 1
            else:
                edge_counts[(n2, n1)] += 1
    ###重新更新一下GFA
    gfa_path = args.g+region+'.gfa'
    out_gfa_path =region+'.filt.gfa'
    with open(gfa_path, 'r') as f_in, open(out_gfa_path, 'w') as f_out:
        for line in f_in:
            line_strip = line.strip()
            # 非L行直接原样输出
            if not line_strip.startswith('L'):
                f_out.write(line)
                continue
            # 解析L行边信息
            parts = line_strip.split('\t')
            from_node = parts[1]
            to_node = parts[3]
            pair = tuple(sorted((from_node, to_node)))
            if edge_counts.get(pair, 0) > int(args.f):
                f_out.write(line)


input_file = args.i #"pathin.1M"
with open(input_file, 'r') as f:
    formatted_lines = [
        f"{parts[0]}:{parts[1]}-{parts[2]}" 
        for line in f 
        if (parts := line.strip().split()) and len(parts) >= 3
    ]


# for region in formatted_lines:
#     para_iden(region)

with ProcessPoolExecutor(max_workers=int(args.t)) as executor:
    futures = {executor.submit(para_iden, seg): seg for seg in formatted_lines}
    for future in as_completed(futures):
        future.result() 





# /home/jmhan/pangenome/software/gfabase load -o test.gfab test.gfa
# /home/jmhan/pangenome/software/gfabase sub  /data/3/users/jmhan/APG/CHM13-APGp1-HPRCp1-HGSVCp3_MC.gfab -o test.gfab CHM13v2#0#chr10:100976501-100978000 --view --range --cutpoints 1
# /home/jmhan/pangenome/software/gfabase load -o test.gfab test.gfa
# /home/jmhan/pangenome/software/gfabase sub test.gfab -o out.gfa CHM13v2#0#chr10:100976501-100978000 --view --range --cutpoints 1
