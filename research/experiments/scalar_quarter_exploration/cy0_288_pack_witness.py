import json,itertools,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
src=next(r for r in json.load(open('work/286_adapted_small_supports.json'))if r['case']=='adjacent');u=s.symbols('u:10');rr,*_=ring(u,s.QQ);C=s.Matrix(src['C']);BB=[[rr.from_expr(q)for q in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in itertools.combinations(range(11),8)if pf(ix)];assert len(indices)==144
records=[]
for j in [0,3,5]:
 F=[]
 for line in open(f'work/288_adjacent_generators{j}.txt'):
  k,f=line.rstrip().split('|');assert int(k)==len(F)+1;F.append(f.replace('^','**'))
 W=[['0']*len(F)for _ in indices]
 for line in open(f'work/288_adjacent_witness{j}.txt'):
  a,b,c=line.rstrip().split('|');W[int(a)-1][int(b)-1]=c.replace('^','**')
 records.append({'cubic':j,'power':2,'generators':F,'witness':W})
zero=['0']*len(indices)
for line in open('work/288_adjacent_zero_witness.txt'):
 k,f=line.rstrip().split('|');zero[int(k)-1]=f.replace('^','**')
Path('research_inputs/scalar_quarter_adjacent_support_witness.json').write_text(json.dumps({'variables':list(map(str,u)),'pf_indices':indices,'charts':records,'zero_cubic':2,'zero_power':2,'zero_witness':zero},indent=2)+'\n')
