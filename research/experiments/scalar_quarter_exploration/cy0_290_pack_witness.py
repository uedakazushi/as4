import json,itertools,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
u=s.symbols('u:12');rr,*_=ring(u,s.QQ);C=s.Matrix(json.load(open('certificates/scalar_quarter_edge_matrix_component_complete_certificate.json'))['C']);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in itertools.combinations(range(11),8)if pf(ix)];F=json.load(open('work/290_edge_coverage_generators.json'));powers=[]
for line in open('work/290_edge_coverage_powers.txt'):
 a,b=line.rstrip().split('|');assert int(a)==len(powers)+1;powers.append(int(b))
W=[['0']*len(F)for _ in indices]
for line in open('work/290_edge_coverage_witness.txt'):
 a,b,c=line.rstrip().split('|');W[int(a)-1][int(b)-1]=c.replace('^','**')
zero=['0']*(len(indices)+1)
for line in open('work/290_h5_boundary_witness.txt'):
 a,c=line.rstrip().split('|');zero[int(a)-1]=c.replace('^','**')
Path('research_inputs/scalar_quarter_edge_nonzero_line_chart_witness.json').write_text(json.dumps({'variables':list(map(str,u)),'pf_indices':indices,'generators':F,'powers':powers,'witness':W,'boundary_power':4,'boundary_witness':zero},indent=2)+'\n')
