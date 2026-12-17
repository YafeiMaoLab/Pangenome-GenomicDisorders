import pandas as pd
import argparse
import pandas as pd
from collections import defaultdict

import warnings

# 忽略所有警告
warnings.filterwarnings('ignore')

parser = argparse.ArgumentParser(description='Pan-VNTR')
parser.add_argument('--fill', help='the fold of W path')
parser.add_argument('--dot', help='chromosome name')
parser.add_argument('--corres', help='chromosome name')
args = parser.parse_args()

df = pd.read_csv(args.fill,sep="\t", index_col=0)  #"reg.out_n"
dfn = pd.read_csv(args.dot,sep="\t",header=None)  #"combined.al"
refinit = pd.read_csv(args.corres,sep="\t",header=None)
refinit_dict = refinit.groupby(0)[1].apply(list).to_dict()
df=df[['0','6']]
dfn=dfn[[2,8]]
df.columns=['sam','win']
dfn.columns=df.columns

df_dict = df.groupby('sam')['win'].apply(list).to_dict()
dfn_dict = dfn.groupby('sam')['win'].apply(list).to_dict()



win = pd.read_csv("new.win",sep="\t",header=None)
win['win']=win[0]+":"+win[1].astype("str")+"-"+win[2].astype("str")
alset=set(win['win'])
df_filtered=pd.concat([df,dfn])

supp_dict=defaultdict(list)
for sam in set(df_filtered['sam']):
	print(sam)
	nset = set(
	df_dict.get(sam, []) + dfn_dict.get(sam, []) + refinit_dict.get(sam, []))
	supp_dict[sam]=list(alset-nset)

suppdf = pd.DataFrame(supp_dict.items(), columns=["sam", "win"])
suppdf_long = suppdf.explode("win", ignore_index=True)
suppdf_long.to_csv('other.reg',sep='\t')
