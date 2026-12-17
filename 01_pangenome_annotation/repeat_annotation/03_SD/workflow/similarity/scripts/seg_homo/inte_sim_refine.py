import pandas as pd
import argparse
import pandas as pd
from collections import defaultdict

import warnings




def get_range_size(range_str):
    try:
        numbers = range_str.split(':')[1].split('-')
        start = int(numbers[0])
        end = int(numbers[1])
        return end - start
    except:
        return float('inf')

# 忽略所有警告
warnings.filterwarnings('ignore')

parser = argparse.ArgumentParser(description='Pan-VNTR')
parser.add_argument('--fill', help='the fold of W path')
parser.add_argument('--dot', help='chromosome name')
parser.add_argument('--dot2', help='chromosome name')
parser.add_argument('--corres', help='chromosome name')
args = parser.parse_args()


df = pd.read_csv(args.fill,sep="\t", index_col=0)  #"reg.out_n"
dfn = pd.read_csv(args.dot,sep="\t",header=None)  ##"combined.al"
dfn2 = pd.read_csv(args.dot2,sep="\t",header=None)  ##"combined.al"
refinit = pd.read_csv(args.corres,sep="\t",header=None)



# df = pd.read_csv("reg.out_n",sep="\t", index_col=0)  #"reg.out_n"
# dfn = pd.read_csv("combined.al",sep="\t",header=None)  ##"combined.al"
# dfn2 = pd.read_csv("combined.al2",sep="\t",header=None)  ##"combined.al"


duplicates = df[df.duplicated(subset=['0', '6'], keep=False)].copy()  ##因为不同的样本有不同的边界扩展 这样的话T2TCHM会多次按照不同的窗口进行计算 现在过滤一下 按照扩展最小的winwdow作为标准
non_duplicates = df[~df.duplicated(subset=['0', '6'], keep=False)]
condition_equal = duplicates['5'] == duplicates['6']
equal_rows = duplicates[condition_equal]  # 这些行会被保留



unequal_rows = duplicates[~condition_equal & ~duplicates['6'].isin(equal_rows['6'])]
unequal_rows['range_size'] = unequal_rows['5'].apply(get_range_size)
kept_unequal = unequal_rows.loc[unequal_rows.groupby(['0', '6'])['range_size'].idxmin()]
final_df = pd.concat([non_duplicates,equal_rows, kept_unequal.drop(['range_size'],axis=1)])
df=final_df



# for sam in list(set(refinit[0])):
# 	A=set(list(df[df['0']==sam]['6']))
# 	D=list(dfn2[dfn2[2]==sam][8])
# 	B=list(dfn2[dfn2[2]==sam][8])
# 	C=list(refinit[refinit[0]==sam][1])
# 	print(sam,len(alset & subset),len(alset))


###process df
x1 = df[(df['1'] == ".") & (df['2'] != ".")]
x2=df[(df['1'] != ".") & (df['2'] == ".")]
x3=df[(df['1'] == ".") & (df['2'] == ".")]
x4=df[(df['1'] != ".") & (df['2'] != ".")]
if len(x1)!=0:
	x1['sim']=x1['2']

if len(x2)!=0:
	x2['sim']=x2['1']

if len(x3)!=0:
	x3['sim']="."

if len(x4)!=0:
	x4['sim']=x4['1'].astype("float")+x4['2'].astype("float")

x4.loc[x4['sim']>1,'sim']=1 ##直接截断
df_end=pd.concat([x1,x2,x3,x4])
df_end['reg'] = df_end['5'].str.split(':').str[1]
df_end[['reg_start', 'reg_end']] = df_end['reg'].str.split('-', expand=True).astype(int)
mask = df_end['reg_end'] - df_end['reg_start'] < 2000
df_end.loc[mask, 'sim'] = df_end.loc[mask, '3']


###process dfn
x1 = dfn[(dfn[3] == ".") & (dfn[4] != ".")]
x2=dfn[(dfn[3] != ".") & (dfn[4] == ".")]
x3=dfn[(dfn[3] == ".") & (dfn[4] == ".")]
x4=dfn[(dfn[3] != ".") & (dfn[4] != ".")]
if len(x1)!=0:
	x1['sim']=x1[4]

if len(x2)!=0:
	x2['sim']=x2[3]

if len(x3)!=0:
	x3['sim']="."

if len(x4)!=0:
	x4['sim']=x4[3].astype("float")+x4[4].astype("float")

x4.loc[x4['sim']>1,'sim']=1 ##直接截断
dfn_end=pd.concat([x1,x2,x3,x4])
dfn_end['reg'] = dfn_end[7].str.split(':').str[1]
dfn_end[['reg_start', 'reg_end']] = dfn_end['reg'].str.split('-', expand=True).astype(int)
mask = dfn_end['reg_end'] - dfn_end['reg_start'] < 2000
dfn_end.loc[mask, 'sim'] = dfn_end.loc[mask, 5]


###process dfn2
x1 = dfn2[(dfn2[3] == ".") & (dfn2[4] != ".")]
x2=dfn2[(dfn2[3] != ".") & (dfn2[4] == ".")]
x3=dfn2[(dfn2[3] == ".") & (dfn2[4] == ".")]
x4=dfn2[(dfn2[3] != ".") & (dfn2[4] != ".")]
if len(x1)!=0:
	x1['sim']=x1[4]

if len(x2)!=0:
	x2['sim']=x2[3]

if len(x3)!=0:
	x3['sim']="."

if len(x4)!=0:
	x4['sim']=x4[3].astype("float")+x4[4].astype("float")

x4.loc[x4['sim']>1,'sim']=1 ##直接截断
dfn2_end=pd.concat([x1,x2,x3,x4])
dfn2_end['reg'] = dfn2_end[7].str.split(':').str[1]
dfn2_end[['reg_start', 'reg_end']] = dfn2_end['reg'].str.split('-', expand=True).astype(int)
mask = dfn2_end['reg_end'] - dfn2_end['reg_start'] < 2000
dfn2_end.loc[mask, 'sim'] = dfn2_end.loc[mask, 5]



df_end_out=df_end[['0','1','2','3','4','7','6','sim','reg_start','reg_end']]
dfn2_end_out=dfn2_end[[2,3,4,5,6,9,8,'sim','reg_start','reg_end']]
dfn_end_out=dfn_end[[2,3,4,5,6,9,8,'sim','reg_start','reg_end']]

df_end_out.columns=['sam','sim1','sim2','sim3','sim4','vscore','window','sim','reg_start','reg_end']
dfn2_end_out.columns=df_end_out.columns
dfn_end_out.columns=df_end_out.columns
df_filtered=pd.concat([df_end_out,dfn_end_out,dfn2_end_out])

ref_reg=df_filtered[df_filtered['sam']=="T2TCHM13"]
ref_reg=ref_reg.drop(['sam'], axis=1)
ref_reg['vscore']=1
refinit.columns=['sam','window']
df_refmer=pd.merge(ref_reg,refinit)
df_filtered_END=pd.concat([df_filtered,df_refmer])
### test duplicates = df_filtered_END[df_filtered_END.duplicated(subset=['sam', 'window'], keep=False)].copy() ##剩下的dup的区域产生的原因是有多个haplotype







# x1 = df[(df['1'] == ".") & (df['2'] != ".")]
# x2=df[(df['1'] != ".") & (df['2'] == ".")]
# x3=df[(df['1'] == ".") & (df['2'] == ".")]
# x4=df[(df['1'] != ".") & (df['2'] != ".")]
# if len(x1)!=0:
# 	x1['sim']=x1['2']

# if len(x2)!=0:
# 	x2['sim']=x2['1']

# if len(x3)!=0:
# 	x3['sim']="."

# if len(x4)!=0:
# 	x4['sim']=x4['1'].astype("float")+x4['2'].astype("float")

# x4.loc[x4['sim']>1,'sim']=1 ##直接截断
# end=pd.concat([x1,x2,x3,x4])

# ##后面需要检查一下 CHM13为什么被分成了很多行
# end['reg'] = end['5'].str.split(':').str[1]
# end[['reg_start', 'reg_end']] = end['reg'].str.split('-', expand=True).astype(int)
# mask = end['reg_end'] - end['reg_start'] < 2000
# end.loc[mask, 'sim'] = end.loc[mask, '3']

# #### refine region
# x1 = dfn[(dfn[3] == ".") & (dfn[4] != ".")]
# x2=dfn[(dfn[3] != ".") & (dfn[4] == ".")]
# x3=dfn[(dfn[3] == ".") & (dfn[4] == ".")]
# x4=dfn[(dfn[3] != ".") & (dfn[4] != ".")]
# if len(x1)!=0:
# 	x1['sim']=x1[4]

# if len(x2)!=0:
# 	x2['sim']=x2[3]

# if len(x3)!=0:
# 	x3['sim']="."

# if len(x4)!=0:
# 	x4['sim']=x4[3].astype("float")+x4[4].astype("float")

# x4.loc[x4['sim']>1,'sim']=1 ##直接截断
# end1=pd.concat([x1,x2,x3,x4])
# end1['reg'] = end1[7].str.split(':').str[1]
# end1[['reg_start', 'reg_end']] = end1['reg'].str.split('-', expand=True).astype(int)
# mask = end1['reg_end'] - end1['reg_start'] < 2000
# end1.loc[mask, 'sim'] = end1.loc[mask, 5]


# ####merge上面两个的结果
# out1=end[['0','1','2','3','4','7','6','sim','reg_start','reg_end']]
# out2=end1[[2,3,4,5,6,9,8,'sim','reg_start','reg_end']]
# out1.columns=['sam','sim1','sim2','sim3','sim4','vscore','window','sim','reg_start','reg_end']
# out2.columns=out1.columns
# df_filtered=pd.concat([out1,out2])


dictal = df_filtered_END.groupby('window').apply(
    lambda g: dict(zip(g.iloc[:, 0], g.iloc[:, 7]))
).to_dict()


dictal_sd = df_filtered_END.groupby('window').apply(
    lambda g: dict(zip(g.iloc[:, 0], g.iloc[:, 4]))
).to_dict()


dictal_vscore = df_filtered_END.groupby('window').apply(
    lambda g: dict(zip(g.iloc[:, 0], g.iloc[:, 5]))
).to_dict()

e=pd.DataFrame(dictal)
end_vscore=pd.DataFrame(dictal_vscore)
SDsddf=pd.DataFrame(dictal_sd)

simdf=e.transpose()
simdf['win']=simdf.index


end_vscoredf=end_vscore.transpose()
end_vscoredf['win']=end_vscoredf.index

SDsddf=SDsddf.transpose()
SDsddf['win']=SDsddf.index




# Z=pd.concat([ano1,ano2])
# Z['win']=Z.index
# Z_filtered = Z[~Z['win'].isin(simdf['win'])]


# ano3=pd.read_csv('reg.out',sep="\t", index_col=0)
# ano3['win']=ano3.index
# ano3_filtered =ano3[~ano3['win'].isin(simdf['win'])]




# END = pd.concat([simdf, ano3_filtered])
simdf.to_csv('sim_n.out',sep='\t')
end_vscoredf.to_csv('vsore_n.out',sep='\t')
SDsddf.to_csv('SDsd_n.out',sep='\t')
