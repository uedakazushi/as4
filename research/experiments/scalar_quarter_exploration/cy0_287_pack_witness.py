import json,itertools,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
src=next(r for r in json.load(open('work/286_adapted_small_supports.json'))if r['case']=='triangle');u=s.symbols('u:10');rr,*_=ring(u,s.QQ);C=s.Matrix(src['C']);BB=[[rr.from_expr(q)for q in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in itertools.combinations(range(11),8)if pf(ix)];assert len(indices)==144
F=[]
for line in open('work/287_triangle_saturation_generators.txt'):
 a,f=line.rstrip().split('|');assert int(a)==len(F)+1;F.append(f.replace('^','**'))
W=[['0']*16 for _ in indices];zero=['0']*len(indices)
for line in open('work/287_triangle_saturation_witness_rows.txt'):
 a,b,c=line.rstrip().split('|');W[int(a)-1][int(b)-1]=c.replace('^','**')
for line in open('work/287_triangle_zero_witness_rows.txt'):
 a,c=line.rstrip().split('|');zero[int(a)-1]=c.replace('^','**')
Path('research_inputs/scalar_quarter_triangle_support_witness.json').write_text(json.dumps({'variables':list(map(str,u)),'pf_indices':indices,'saturation_cubic':0,'saturation_exponent':2,'saturation_generators':F,'saturation_witness':W,'zero_cubic':5,'zero_exponent':2,'zero_witness':zero},indent=2)+'\n')
