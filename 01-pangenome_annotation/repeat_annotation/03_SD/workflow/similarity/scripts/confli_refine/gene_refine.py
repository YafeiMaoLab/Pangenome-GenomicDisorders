import pandas as pd
import argparse
import warnings


warnings.filterwarnings('ignore')
parser = argparse.ArgumentParser(description='refine file')
parser.add_argument('--dot', help='the dot file')
parser.add_argument('--conflict', help='the coflict fine')
args = parser.parse_args()


dot=args.dot
confli=args.conflict
dot_vscore_regdf = pd.read_csv(dot,sep="\t",header=None)
dot_vscore_regdf.iloc[:, 7] = dot_vscore_regdf.iloc[:, 0].str.split('@').str[0]
dot_vscore_regdf.iloc[:, 0] = (
    dot_vscore_regdf.iloc[:, 0]
    .str.split('@', n=1)
    .str[1]
)
dot_vscore_regdf['name']=dot_vscore_regdf[0]+":"+dot_vscore_regdf[3].astype("str")+"-"+dot_vscore_regdf[4].astype("str")
DOT=dot_vscore_regdf[[7,"name"]]
DOT.columns=['sam','win']


dot_vscore_regdf = pd.read_csv(confli,sep="\t",header=None)
dot_vscore_regdf['name']=dot_vscore_regdf[2]+":"+dot_vscore_regdf[5].astype("str")+"-"+dot_vscore_regdf[6].astype("str")
CONFILCT_tem=dot_vscore_regdf[[1,"name"]]
CONFILCT = CONFILCT_tem.copy()
col = CONFILCT.columns[0]   # 这个是 1

CONFILCT[col] = CONFILCT[col].str.split(',')
CONFILCT = CONFILCT.explode(col, ignore_index=True)
CONFILCT.columns=['sam','win']

out=pd.concat([DOT,CONFILCT])
out.to_csv("refine.in", sep="\t", index=False)
