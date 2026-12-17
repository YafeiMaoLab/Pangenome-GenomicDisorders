"""Use the configured TR length budget for every search window."""
from legacy.tr_motif import MOTIF

MAX_WINDOW_BP = MOTIF["max_tr_bp"]


def exceeds_limit(start, end):
    return end - start > MAX_WINDOW_BP


def legacy_guard(source):
    marker = '    enal=b\n'
    if source.count(marker) != 1:
        raise ValueError('Legacy initial-window assignment changed')
    guard = '''    if b-a > MAX_WINDOW_BP:
        window_exclusions[str(index)] = dict(start=int(a),end=int(b),contig=row['chr'])
        poslis=[row[0],0,sam,row['chr'],a,b,row['5'],-1,row['1'],row['2'],row['3'],row['5']]
        record_meta.append((int(index),0,0))
        alldflis.append(poslis)
        continue
'''
    return 'window_exclusions={}\n' + source.replace(marker, marker + guard.replace('MAX_WINDOW_BP', str(MAX_WINDOW_BP))) + "\nwith open(args.o+'.window_exclusions.json','w') as _f:json.dump(window_exclusions,_f)\n"


def mapping_audit(source):
    """Rebuild old initial windows without any motif counting."""
    prefix = source.split('def generate_motif_pos', 1)[0]
    return prefix + f"MAX_WINDOW_BP={MAX_WINDOW_BP}\n" + '''
window_exclusions={}
for index,row in examin.iterrows():
    segments=row['13'].split(',')+[str(row['12'])]
    path=row['corres_path']
    a=min(pd.Series(segments).map(dic_pos_s[path]))
    b=max(pd.Series(segments).map(dic_pos_e[path]))
    if b-a>MAX_WINDOW_BP:
        window_exclusions[str(index)]=dict(start=int(a),end=int(b),contig=row['chr'])
with open(args.o+'.window_exclusions.json','w') as _f:json.dump(window_exclusions,_f)
'''
