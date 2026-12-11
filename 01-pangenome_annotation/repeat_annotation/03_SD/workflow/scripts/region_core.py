import bisect,csv,json,gzip
from pathlib import Path
from collections import defaultdict
from sd_status_classifier import normalize,candidate,classify,coordinate
def merged(v):
 out=[]
 for s,e in sorted(v):
  assert 0<=s<e
  if out and s<=out[-1][1]:out[-1][1]=max(out[-1][1],e)
  else:out.append([s,e])
 return out
def readbed(p):
 d=defaultdict(list)
 with p.open() as f:
  for l in f:
   if not l.strip() or l.startswith('#'):continue
   c,s,e,*_=l.split();d[c.split('#')[-1]].append((coordinate(s),coordinate(e)))
 out={}
 for c,v in d.items():
  v=merged(v);out[c]=([s for s,e in v],[e for s,e in v])
 return out
def covered_bp(idx,s,e):
 starts,ends=idx;i=max(0,bisect.bisect_right(starts,s)-1);total=0
 while i<len(starts) and starts[i]<e:
  total+=max(0,min(e,ends[i])-max(s,starts[i]));i+=1
 return total

def overlap(idx,s,e):
 starts,ends=idx;i=bisect.bisect_left(starts,e)-1
 return i>=0 and ends[i]>s
class Masks:
 def __init__(self,cohort):self.root=REGION_ROOT/cohort/'results/samples';self.cache={}
 def check(self,interval):
  full,s,e=interval;name,hap,contig=full.split('#');k=name+'_'+hap
  if not (self.root/k).is_dir() and name in ['CHM13','CHM13v2']:k=('CHM13' if name=='CHM13v2' else 'CHM13v2')+'_'+hap
  if k not in self.cache:
   p=self.root/k;a=readbed(p/'A.acrocentric_nodes.bed');b=readbed(p/'B.chrY_pair_regions.bed');ab={}
   for chrom in a.keys()|b.keys():
    spans=merged(list(zip(*a.get(chrom,([],[]))))+list(zip(*b.get(chrom,([],[])))))
    ab[chrom]=([s for s,e in spans],[e for s,e in spans])
   self.cache[k]=(readbed(p/'C.graph_anchor.bed'),ab)
  c,ab=self.cache[k];bp=covered_bp(c.get(contig,([],[])),s,e);hitc=bp==e-s;hitab=overlap(ab.get(contig,([],[])),s,e)
  return dict(sample_key=k,contig=contig,start=s,end=e,fully_covered_C=hitc,C_covered_bp=bp,C_required_bp=e-s,C_coverage=bp/(e-s),overlap_AB=hitab,keep=hitc and not hitab)
def groups(rows):
 gg=defaultdict(list)
 for i,r in enumerate(rows):
  n=normalize(r);k=(n['a'][0],n['b'][0],n['sa'],n['sb'],n['orient']) if n['sa'] else ('row',i)
  gg[k].append((r,n))
 return gg.values()
def schema_rows(path,fields):
 with path.open() as f:
  for no,l in enumerate(f,1):
   v=l.rstrip('\r\n').split('\t')
   if v==fields:continue
   if not l.strip():continue
   if len(v)!=len(fields):raise ValueError(f'{path}:{no}: expected {len(fields)} columns, got {len(v)}')
   yield no,dict(zip(fields,v))
