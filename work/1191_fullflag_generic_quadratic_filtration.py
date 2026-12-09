import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
z,t=s.symbols('z t');L=(z+1)*(z+2)*(z*z-2);g=z*(z+2)/(z*z-2);points=[s.eye(4)[:,j]for j in range(3)]
for eps,sign in((1,1),(-1,-1),(1,-1),(-1,1)):
 aa=z+1-eps*s.I;N=-((1+eps*s.I)*z*z+(1+2*eps*s.I)*z-1+eps*s.I)+sign*(1+eps*s.I)*t;y=N/aa;points.append(s.Matrix([1,-(z+1-eps*s.I)/z-(1-eps*s.I)*y/z,y,eps*s.I*g]))
rec=json.loads(Path('work/1187_fullflag_sqrt6_linear_filtration_report.json').read_text());field=s.QQ.algebraic_field(s.I,s.sqrt(6));samplepoints=[DM.from_Matrix(s.Matrix([s.sympify(co)for co in pp]).T).convert_to(field)for pp in rec['points']]
def rb(M):
 rr,piv=M.rref();return rr.extract(range(len(piv)),range(M.shape[1]))
def key(M):return tuple(tuple(row)for row in M.to_list())
subsets={0:()};table={int(j):tuple(edge)for j,edge in rec['filtration'].items()}
for j in table:
 rows=rec['subspaces'][j];wanted=DM.from_Matrix(s.Matrix([[s.sympify(co)for co in row]for row in rows])).convert_to(field);kk=key(wanted);rank=wanted.shape[0]
 for subset in combinations(range(len(points)),rank):
  M=samplepoints[subset[0]]
  for k in subset[1:]:M=M.vstack(samplepoints[k])
  if key(rb(M))==kk:subsets[j]=subset;break
 assert j in subsets
SS={j:s.Matrix([list(points[k])for k in subset])for j,subset in subsets.items()};SS[0]=s.zeros(0,4);SS[rec['full']]=s.eye(4);D=build_model(True,'simple3_flag_full');vals=json.loads(Path('work/1166_fullflag_branch1_growth_report.json').read_text())['coords'];C=D['matrix'].subs({D['symbols'][int(j)]:s.sympify(co,locals={'z':z})for j,co in vals.items()}).applyfunc(s.cancel);w=list((D['frame']*C*D['frame'].T).applyfunc(s.cancel));G=z*(z+1)*(z+2)*(z*z-2)*((z+1)**2+1);print('SUBSETS',subsets,'TABLE',table,flush=True)
certificate=certify_quadratic_cover_filtration(w,z,t,L,SS,points,table,rec['full'],G,sample_n=1,sample_t=s.sqrt_mod(-6,1009),sample_prime=1009,sample_i=s.sqrt_mod(-1,1009));certificate['point_subsets']=subsets;certificate['points']=[list(map(str,p))for p in points];Path('work/1191_fullflag_generic_quadratic_filtration_report.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('FULLFLAG_QUADRATIC_COVER_FILTRATION_PASS',flush=True)
