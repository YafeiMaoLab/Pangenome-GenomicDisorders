import argparse
import warnings


warnings.filterwarnings('ignore')

parser = argparse.ArgumentParser(description="****")

# parser.add_argument("--i", help="input")
parser.add_argument("--p", help="process")
args = parser.parse_args()

# regionuniq=args.region
# regionuniq="chr17:544001-762500"
# regionuniq="chr10:59948501-60002500"
import pandas as pd
import numpy as np
import multiprocessing as mp
from collections import Counter

# for reg in set(alPath['region']):
def process_line(reg):
    print(reg)
    subpathal=alPath[alPath['region']==reg]
    subpathal.to_csv('../PATH_n/'+reg+'.path.dou.bef',index=False,header=False,sep="\t")
    return 0



# alPath=pd.read_csv(args.i,sep="\t",header=None) ##"chr6_pathin.path"

alPath_name=pd.read_csv('../GFA/n_out_update_filt',sep="\t",header=None) ##"chr6_pathin.path"
unique_regions_lis=[]
for reg in alPath_name[3]:
    print(reg)
    alPath=pd.read_csv(reg+'.path.dou.bef',sep="\t",header=None) ##"chr6_pathin.path"
    spli=alPath[1].str.split("@")
    alPath['region']=spli.str[0]
    alPath['sam_sub']=spli.str[1]
    alPath['hap']=spli.str[2]
    alPath['sam'] = alPath['sam_sub'] + "_" + alPath['hap']
    alPath[0]=alPath[2].str.count(',')
    unique_regions = list(alPath["region"].unique())
    unique_regions_lis.extend(unique_regions)
    with mp.Pool(10) as pool:
        res=pool.map(process_line, set(alPath['region']))




df_region_unique = pd.DataFrame(unique_regions_lis)
df_region_unique[["tag", "coord_str"]] = df_region_unique[0].str.split(":", n=1, expand=True)
df_region_unique[["start", "end"]] = df_region_unique["coord_str"].str.split("-", n=1, expand=True)
df_region_unique[['tag','start','end']].to_csv('pathin.1k.sim.END.init',index=False,header=False,sep="\t")

# command='cat '+regionuniq+'.path.dou.end |grep -E "' + str(A)+'+|' + str(A) +'-" |grep -E "' +str(B)+'+|' + str(B) + '-" >'+regionuniq+'.path.dou.end.filt'
# command='cat '+regionuniq+'.path.dou |grep -E "' + str(A)+'+|' + str(A) +'-" |grep -E "' +str(B)+'+|' + str(B) + '-" >'+regionuniq+'.path.dou.filt'

# print(command)
# subprocess.run(command,shell=True)