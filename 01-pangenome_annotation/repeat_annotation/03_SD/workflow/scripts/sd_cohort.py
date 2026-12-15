"""Single APG cohort authority: explicit second column of del.hprc1.sam.lis."""
import csv
from pathlib import Path
SAMPLE_LIST=Path('/home/jmhan/project/APG_v1/run_decom/data/del.hprc1.sam.lis')
def read_sample_list(path=SAMPLE_LIST):
 result=[]
 with open(path) as f:
  for n,row in enumerate(csv.reader(f,delimiter='\t'),1):
   if not row or not row[0].strip() or row[0].startswith('#'):continue
   if len(row)<2 or not row[1].strip():raise ValueError(f'{path}:{n}: missing sample column 2')
   result.append(row[1].strip())
 if len({s.casefold() for s in result})!=len(result):raise ValueError('Duplicate cohort sample')
 return result
def tag(cohort):return 'APG_noHPRC1' if cohort=='APG' else cohort
def matrix_path(base,cohort):
 # base is the APG code root, not the parent containing APG/HPRC.
 return Path(base)/f'SMK/sd_matrix_workflow/results_{tag(cohort)}_pairwise/all_samples.anchor_status.csv'
def reference_prefix(base,cohort):return Path(base)/f'run/summ_len/{tag(cohort)}'
def representatives_dir(base,cohort):return Path(base)/('run/summ_len/APG.noHPRC1.nonreference' if cohort=='APG' else 'run/summ_len/HPRC.nonreference')
def af_dir(base,cohort):return Path(base)/f'run/summ_len/{tag(cohort)}.nonreference_AF'
