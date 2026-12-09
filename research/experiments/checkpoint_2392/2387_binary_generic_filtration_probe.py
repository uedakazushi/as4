"""Finite field point four-cycle and Koszul-flag pattern discovery only."""
import runpy,json,re,itertools,io,contextlib
from pathlib import Path
ns=runpy.run_path('work/2385_binary_generic_point_annihilators.py');p=ns['p'];R=ns['R'];W=ns['W'];s=ns['sym'];x,y,z=s.symbols('x y z');rec=ns['rec'];txt=rec['stdout']
G=[s.sympify(re.search(r'G\['+str(k)+r'\]=(.*)',txt).group(1).replace('^','**'))for k in range(1,5)]
H2=s.Poly(G[1],y).coeff_monomial(y);rho=[]
for f in rec['rho_factors']:
 if len(f['coefficients'])==2:
  rr=-f['coefficients'][0]%p
  if int(H2.subs(z,rr))%p==0:rho.append(rr)
assert len(rho)==2
rho0=rho[0];b=int(s.Poly(G[2],y).coeff_monomial(y).subs(z,rho0))%p;c=int(s.Poly(G[2],y).coeff_monomial(1).subs(z,rho0))%p;roots=s.sqrt_mod((b*b-4*c)%p,p,all_roots=True);assert len(roots)==2
yy=(-b+int(roots[0]))*pow(2,-1,p)%p;xx=-int((G[3]-x).subs({y:yy,z:rho0}))%p;seed=[1,xx,yy,rho0]
from flint import nmod_mat,nmod
def nextpoint(point):
 mm=[[sum(R[4*i+l][j]*point[l]for l in range(4))%p for j in range(6)]for i in range(4)];K,nullity=nmod_mat(mm,p).transpose().nullspace();assert nullity==1;out=[int(K[j,0])for j in range(4)];assert out[0];iv=pow(out[0],-1,p);return[v*iv%p for v in out]
cycle=[seed]
for k in range(3):cycle.append(nextpoint(cycle[-1]))
assert nextpoint(cycle[-1])==seed and len({tuple(v)for v in cycle})==4
sqrt5=int(s.sqrt_mod(5,p,all_roots=True)[0]);ff=ns['sf'](ns['ns']['f']);nil=[[0,1,ff*(-3+sqrt5)*pow(2,-1,p)%p,0],[0,1,ff*(-3-sqrt5)*pow(2,-1,p)%p,0]]
# E1 points transform contragrediently under cubic descent: c/b gains Z³=f.
for v in nil:assert all(sum(R[4*i+l][j]*v[i]*v[l]for i in range(4)for l in range(4))%p==0 for j in range(6))
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
class Adapter:
 zero=nmod(0,p);one=nmod(1,p)
 def __call__(self,v):return v if isinstance(v,nmod)else nmod(int(v)%p,p)
F=NativeQuadraticFunctionField(Adapter(),1)
from apolar_native_quadratic_filtration import certify
reference=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text());table={int(j):tuple(v)for j,v in reference['filtration'].items()};subsets={int(j):v for j,v in reference['ideal_point_subsets'].items()}
attempts=[];answer=None
for swap in range(2):
 for shift in range(4):
  points=nil[swap:]+nil[:swap]+cycle[shift:]+cycle[:shift];spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};log=io.StringIO()
  try:
   with contextlib.redirect_stdout(log):result=certify(sum(W,[]),F,lambda v:int(v.a+v.b),p,spaces,points,table,int(reference['full']),unit_callback=lambda n:None)
  except (AssertionError,StopIteration)as error:
   attempts.append({'nil_swap':swap,'cycle_shift':shift,'failure':str(error),'log':log.getvalue()});continue
  answer={'nil_swap':swap,'cycle_shift':shift,'points':points,'colon_count':len(table),'pivot_count':len(result['pivot_norms'])};attempts.append({'nil_swap':swap,'cycle_shift':shift,'status':'GF_PATTERN_PASS','log':log.getvalue()});break
 if answer:break
report={'scope':'FINITE FIELD DISCOVERY ONLY, no characteristiczero or closedregularity theorem','prime':p,'four_cycle':cycle,'nilpoints':nil,'filtration_pattern':answer,'attempts':attempts}
Path('work/2387_binary_generic_filtration_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('GF_POINT_4_CYCLE',cycle,flush=True);print('GF_FILTRATION_PATTERN',answer,flush=True)
