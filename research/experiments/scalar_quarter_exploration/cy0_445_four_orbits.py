import json,sympy as s
from pathlib import Path
from itertools import combinations,permutations
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());ww=[tuple(w)for w in D['weights']];ri=[j for j,w in enumerate(ww)if w!=(1,1,1,1)];lookup={w:j for j,w in enumerate(ww)};todo=set(combinations(ri,4));orbits=[]
while todo:
 rep=min(todo);orb={tuple(sorted(lookup[tuple(ww[j][p[k]]for k in range(4))]for j in rep))for p in permutations(range(4))};assert orb<=todo;todo-=orb;rank=s.Matrix([ww[j]for j in rep]).rank();orbits.append({'representative':rep,'size':len(orb),'rank':rank})
print('FOUR_ORBITS',len(orbits),'RANKS', {r:sum(v['rank']==r for v in orbits)for r in[2,3,4]},flush=True)
for j,v in enumerate(orbits):print(j,v,flush=True)
Path('work/445_four_orbits.json').write_text(json.dumps(orbits,indent=2)+'\n')
