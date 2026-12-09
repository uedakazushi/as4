from pathlib import Path
import json,sys,itertools,time
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();m=build_double_cubic_point_model('.');data=json.load(open('work/5730_double_r2_simple_plane.json'))['matrix'];cx=fmpq_mpoly_ctx.get(('s','f','w','tau'));ss,ff,ww,tt=cx.gens();z=cx.constant(0);tau,lam=S.symbols('tau lam');images=[]
def poly(cs):return sum((cx.constant(fmpq(c))*tt**j for j,c in enumerate(cs)),z)
for row in data:
 assert all(len(c['d'])==1 for c in row);images.append(sum((poly(c['n'])/fmpq(c['d'][0])*v for c,v in zip(row,[ss,ff,ww])),z))
qs=[p.compose(*(images+[tt]))for p in m['normalized_Q']];family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));aux=[]
for text in family['quadrics']:
 p=z
 for (i,j,a,b,c),co in fmpq_mpoly(text,qc).to_dict().items():
  power=2-int(j)+int(c);assert power>=0 and power%2==0;p+=co*fmpq(1,4)**int(a)*fmpq(17,4)**int(b)*ss**int(i)*ff**int(j)*ww**(2-int(i)-int(j))*tt**(power//2)
 aux.append(p)
mons=sorted({tuple(w.count(i)for i in range(3))for w in itertools.combinations_with_replacement(range(3),2)})
def coeffs(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(ex[:3],{})[ex[3]]=c
 return [sum((S.Rational(str(v))*tau**j for j,v in dd.get(ex,{}).items()),S.S.Zero)for ex in mons]
A=S.Matrix.hstack(*(S.Matrix(coeffs(p))for p in aux));B=S.Matrix.hstack(*(S.Matrix(coeffs(p))for p in qs));positions=next((i,j)for i in range(6)for j in range(i+1,6)if S.expand(A[i,0]*A[j,1]-A[i,1]*A[j,0])!=0);inv=A[list(positions),:].inv();R=(inv*B[list(positions),:]).applyfunc(S.cancel);assert (A*R-B).applyfunc(S.cancel)==S.zeros(6,15);den=S.Poly(1,tau)
for v in R:den=S.lcm(den,S.Poly(S.denom(v),tau))
N=(R*den.as_expr()).applyfunc(S.cancel);assert all(S.denom(v).is_number for v in N);g=S.Poly(0,tau)
for i in range(15):
 for j in range(i+1,15):g=S.gcd(g,S.Poly(S.expand(N[0,i]*N[1,j]-N[0,j]*N[1,i]),tau))
def conic(p):
 cs=dict(zip(mons,coeffs(p)));M=S.zeros(3)
 for i in range(3):
  ex=[0]*3;ex[i]=2;M[i,i]=cs.get(tuple(ex),0)
  for j in range(i+1,3):
   ex=[0]*3;ex[i]=ex[j]=1;M[i,j]=M[j,i]=cs.get(tuple(ex),0)/2
 return M
M0,M1=map(conic,aux);det=S.factor((M1+lam*M0).det());out={'status':'PASS_EXACT_SIMPLE_PLANE_QUADRIC_SPAN_AND_PENCIL_DISCOVERY','original15Q_in_aux2_span_every_coefficient':True,'source_coefficient_matrix':[[str(v)for v in row]for row in R.tolist()],'source_coefficient_common_denominator':str(S.factor(den.as_expr())),'gcd_all105_source_coefficient_max_minors':str(S.factor(g.as_expr())),'auxiliary_two_quadrics':list(map(str,aux)),'conic_pencil_det':str(det),'auxiliary_coefficient_matrices':[[[str(v)for v in row]for row in M.tolist()]for M in [M0,M1]],'seconds':time.monotonic()-st};Path('work/5754_simple_plane_original_quadrics_and_flatness.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items()if k not in ['source_coefficient_matrix','auxiliary_two_quadrics','auxiliary_coefficient_matrices']},indent=2),flush=True)
