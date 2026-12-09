import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from apolar_linear_multivariate_filtration import certify_apolar_linear_multivariate_filtration
D=build_model(True,'simple3_lambda2');z=s.Symbol('z');t0=(1+s.I)/2;zz0=-3*(1+s.I)/2;den=z*z-4*s.I;n=-((1+s.I)*z+3*s.I)/den;t=s.factor(t0+z*n);h=s.Rational(3,2)-2*n;G=den*z*(3*z+4+4*s.I)*(z+1+s.I)*(z+2+2*s.I)
assert s.cancel(t*t-s.I*(2*n-1)*(4*n-1)/2)==0
ell=lambda tt:s.Matrix([h+tt,(1+s.I)*(-4*n+2*tt+2-s.I)/(4*n-3),-1+s.I,1]).applyfunc(s.cancel)
mm=lambda tt:s.Matrix([h-s.I*tt,(-1-s.I)*(-4*s.I*n+2*tt-1+2*s.I)/(4*n-3),-1-s.I,1]).applyfunc(s.cancel)
points=[s.eye(4)[:,j]for j in range(3)]+[ell(-t),mm(-t),mm(t),ell(t)];r=json.loads(Path('work/1132_lambda2_general_linear_filtration_report.json').read_text());table={int(j):tuple(e)for j,e in r['filtration'].items()};ids={0}|set(table)|{e[0]for e in table.values()}|{e[2]for e in table.values()};p0=[p.subs(z,zz0).applyfunc(s.simplify)for p in points];spaces={0:s.zeros(0,4)};subsets={}
def rb(M):
 M=DM.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I);E,pp=M.rref();return E.extract(list(range(len(pp))),list(range(M.shape[1])))
for j in ids-{0}:
 target=rb(s.Matrix([[s.sympify(co)for co in row]for row in r['subspaces'][j]]));rank=target.shape[0]
 for subset in combinations(range(7),rank):
  S=s.Matrix.vstack(*[p0[k].T for k in subset])
  if rb(S)==target:subsets[j]=subset;spaces[j]=s.Matrix.vstack(*[points[k].T for k in subset]);break
 assert j in spaces,('No point basis',j)
print('IDEAL_GENERATING_SUBSETS',subsets,flush=True)
vals={int(j):s.sympify(co,locals={'n':n})for j,co in json.loads(Path('research_inputs/scalar_quarter_finite_three_simple_lambda2_main_candidates.json').read_text())[0].items()};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);report=certify_apolar_linear_multivariate_filtration(list(W),(z,),spaces,points,table,r['full'],G,(zz0,));report.update({'n':str(n),'t':str(t),'domain':str(G),'point_vectors':[[str(co)for co in p]for p in points],'ideal_generating_subsets':subsets});Path('work/1140_lambda2_uniform_linear_filtration_report.json').write_text(json.dumps(report,indent=2,default=str)+'\n');print('ALL_PARAMETER_LINEAR_FILTRATION_PASS',report['unit_minors'],flush=True)
