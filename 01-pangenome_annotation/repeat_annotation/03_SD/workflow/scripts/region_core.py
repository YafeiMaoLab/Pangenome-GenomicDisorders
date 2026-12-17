import bisect,csv,json,gzip
from pathlib import Path
from collections import defaultdict
from sd_status_classifier import normalize,candidate,classify,coordinate,region
def merged(v):
 out=[]
 for s,e in sorted(v):
  if not 0 <= s < e: raise ValueError(f"Invalid BED interval: {s}-{e}")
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
def overlap(idx,s,e):
 starts,ends=idx;i=bisect.bisect_left(starts,e)-1
 return i>=0 and ends[i]>s
def write_discovery_mask(source, target, reference):
    """Bedtools requires exact contig names, including graph prefixes."""
    intervals = readbed(Path(source)) if source else {}
    with open(target, "w") as bed:
        for chrom, (starts, ends) in intervals.items():
            names = [chrom]
            if reference:
                names.append(f"{reference['name']}#{reference['haplotype']}#{chrom}")
            for name in names:
                for start, end in zip(starts, ends):
                    print(name, start, end, sep="\t", file=bed)


class ReferenceMask:
    def __init__(self, cfg):
        self.index = readbed(Path(cfg["mask"])) if cfg.get("mask") else {}
        self.references = set(cfg["reference_samples"])
        self.references.add(cfg.get("native_reference_key"))
        self.references.update(row["w_name"] for row in cfg.get("shared_plan", {}).get("samples", [])
                               if row["role"] == "reference")
        self.aliases = cfg.get("pair_key_aliases", {})

    def check(self, anchor):
        result = dict(anchor=anchor, overlap_mask=False)
        if not self.index:
            return result
        chrom, start, end = region(anchor)
        if chrom.count("#") >= 2:
            genome, hap, chrom = chrom.split("#", 2)
            key = genome + "_" + hap
            if self.aliases.get(key, key) not in self.references and not (genome in self.references and hap == "0"):
                return result
        result["overlap_mask"] = overlap(self.index.get(chrom, ([], [])), start, end)
        return result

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
