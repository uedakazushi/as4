"""Exact original Pfaffian tangent projection at two proved AS points; no global-coverage inference."""
import json,itertools,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
import sys
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];chart=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);ys=s.Rational(-1,4);special=N.subs({x:0,y:ys});family=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family.json').read_text());r=s.Symbol('r',real=True);points={'A':[0,-1,0,0,s.Rational(1,2),0,0,ys,1,0,1,0],'B':[s.cancel(s.sympify(c,locals={'r':r}).subs(r,-1))for c in family['u']]};records=[]
for name,coordinates in points.items():
 uu=s.Matrix(coordinates);C=s.zeros(12)
 for value,(a,b)in zip(special*uu,PAIRS):C[a,b]=value;C[b,a]=-value
 @lru_cache(None)
 def pf(ix):
  if not ix:return s.Integer(1)
  return sum(((-1 if j%2==0 else 1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),s.Integer(0))
 assert pf(tuple(range(6)))
 derivatives=s.Matrix.hstack(special,N.diff(x).subs({x:0,y:ys})*uu,N.diff(y).subs({x:0,y:ys})*uu);J=[]
 for pair in itertools.combinations(range(6,12),2):
  ix=tuple(range(6))+pair;assert pf(ix)==0;row=s.zeros(1,14)
  for j in range(8):
   for k in range(j+1,8):
    a,b=ix[j],ix[k];co=(-1)**(j+k+1)*pf(tuple(ix[t]for t in range(8)if t not in [j,k]));entry=PAIRS.index((a,b));row+=co*derivatives[entry,:]
  J.append(list(row))
 J=s.Matrix(J);ker=J.nullspace();projection=s.Matrix.hstack(*[v[12:14,:]for v in ker]);assert J*s.Matrix.hstack(*ker)==s.zeros(15,len(ker));record={'point':name,'y':str(ys),'tangent_dimension':len(ker),'parameter_projection_rank':projection.rank(),'dx_values':[str(v[12])for v in ker],'dy_values':[str(v[13])for v in ker]};records.append(record);print('EXACT_ORIGINAL_PFAFFIAN_TANGENT',record,flush=True)
Path('work/2710_projection_tangent_at_known_AS.json').write_text(json.dumps({'status':'EXACT_TWO_POINT_TANGENT_ONLY_NOT_GLOBAL_COVERAGE','records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
