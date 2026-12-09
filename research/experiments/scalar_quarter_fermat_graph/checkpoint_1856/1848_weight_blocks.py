import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
exec(Path('work/1841_three_full_primitive_input.py').read_text())
from scalar_quarter_fixed_projection_kernel import PAIRS
frameweights=[3,1,2,0,0,0,3,1,2,2,1,3]
weights=[frameweights[PAIRS[row][0]]^frameweights[PAIRS[row][1]]^(3 if e%2 else 0) for row,e in zip(rec['free_rows'],exponents)]+[2,3,1]
def character(mon):
 out=0
 for w,e in zip(weights,mon):
  if e%2:out^=w
 return out
source_weights=[]
for j,p in enumerate(sources):
 cc={character(mon) for mon in p.to_dict()};assert len(cc)==1,(j,cc);source_weights.append(next(iter(cc)))
target_weights=[]
for j,p in enumerate(targets):
 cc={character(mon) for mon in p.to_dict()};assert len(cc)==1,(j,cc);target_weights.append(next(iter(cc)))
print('ALL_SOURCE_TARGET_PARITY_HOMOGENEITY_PASS','weights',weights,'target_weights',target_weights,flush=True)
Path('work/1848_weight_blocks.json').write_text(json.dumps({'variable_weights':weights,'source_weights':source_weights,'target_weights':target_weights},indent=2)+'\n')
