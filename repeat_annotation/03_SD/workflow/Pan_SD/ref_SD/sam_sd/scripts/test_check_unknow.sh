cd ~/project/APG/github/05_Pan-SD_RUN/HPRC/run/02_refSD/sam_cor/1_SD_CANPATH/output
cat *hig* >x
cat x |grep "UNKNOW" >UNKNOW.reg
less -S UNKNOW.reg  |grep "HG00097_2"  >HG00097_2.tes


sam="HG00097_2"
CHR = "chrX"
cordir="~/project/HPRC_v2/run_decom/run/01_preproc/conti_path/" ##存储了query染色体和ref染色体的相关性文件
workdir="/data/3/users/jmhan/HPRC2/graph_anchor/" ##存储了每个样本对应的segment和位置
inputpos='/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/02_refSD/sam_cor/1_SD_CANPATH/split/SD.single.chrX.path.txt'

lis_cmd = f"cat {cordir}/{sam}_REFcor.list | grep '@{CHR}@' | cut -f2"
lis = subprocess.check_output(lis_cmd, shell=True, text=True).strip()
