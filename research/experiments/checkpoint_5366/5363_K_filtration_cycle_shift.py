from pathlib import Path
import sys,types,json,time,functools
import sympy as S
from flint import fmpq_poly
sys.path.insert(0,'code')
from first_I_tzero_Szero_K_geometry import build_Szero_K_tensors
from first_I_resonant_fzero_uniform_Koszul import point_quadratic,null
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from exact_gaussian_multivariate_function import NativeQuadraticFraction,GaussianMultivariateFraction
from apolar_finite_filtration_basis_trace import certify
st=time.monotonic();gl=dict(point_quadratic.__globals__);gl['NativeQuadraticFunctionField']=IteratedQuadraticAlgebra;point=types.FunctionType(point_quadratic.__code__,gl)
d=build_Szero_K_tensors('.');F=d['F'];R=d['R'];W=d['W'];Q,psi,up,um=point(F,R,0);chart=0;print('POINT_READY',time.monotonic()-st,flush=True)
RQ=[[Q(c)for c in row]for row in R]
def nextpoint(v):
 M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;v=ker[0];j=next(j for j in [0,3,1,2]if v[j]);return[c/v[j]for c in v]
points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[0]for c in psi];v=first
for j in range(4):points.append(v);v=nextpoint(v);print('CYCLE_STEP',j,time.monotonic()-st,flush=True)
assert v==first
p=1009;im=int(S.sqrt_mod(-1,p,all_roots=True)[0]);rm=int(S.sqrt_mod(2,p,all_roots=True)[0])
def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def leaf(v,at):return(scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
def base(v,at):return(leaf(v.a,at)+rm*leaf(v.b,at))%p
for at in range(2,40):
 try:
  qs=S.sqrt_mod(base(Q.square,at),p,all_roots=True)
  if not qs:continue
  qm=int(qs[0]);sample=lambda v:(base(v.a,at)+qm*base(v.b,at))%p
  assert all(any(sample(c)for c in row)for row in points)
  if len({tuple(sample(c)for c in row)for row in points})<6:continue
  break
 except (ZeroDivisionError,ValueError,AssertionError):continue
else:raise AssertionError('NO_SAMPLE')
print('SIX_POINTS_PASS','embedding',p,im,rm,at,qm,time.monotonic()-st,flush=True)
points=points[:2]+points[3:]+points[2:3]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
polys={}
def put(p):
 assert p;polys[str(p)]=p
 def unused():pass
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(v.den)
 else:walk(v.a);walk(v.b)
for v in d['V']+W+[v for row in points for v in row]+[Q.square]:walk(v)
for v in norms+[Q.square]:
 nn=full_norm(v);assert nn;walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
factors={}
for pol in polys.values():
 dd=pol.to_dict();degree=max(ex[0]for ex in dd);pp=fmpq_poly([dd.get((j,),0)for j in range(degree+1)])
 for fac,mul in pp.factor()[1]:
  if fac.degree()>0:fac=fac/fac.leading_coefficient();factors[tuple(map(str,fac.coeffs()))]=fac
D=fmpq_poly([1])
for key in sorted(factors,key=lambda k:(len(k),k)):D*=factors[key]
report={'status':'PASS_GENERIC_K_FAMILY_FINITE_KOSZUL_FILTRATION_LOCALIZATIONS','point_extension_square':encode(Q.square),'points':[[encode(v)for v in row]for row in points],'embedding':[p,im,rm,at,qm],'finite_filtration':result,'unit_norms':len(norms),'all_denominator_and_norm_factors':[list(k)for k in sorted(factors,key=lambda k:(len(k),k))],'D_degree':D.degree(),'D_coefficients':list(map(str,D.coeffs())),'seconds':time.monotonic()-st,'all_closed_exceptions_classified':False};Path('work/5363_K_filtration_cycle_shift.json').write_text(json.dumps(report,indent=2)+'\n');print('FILTRATION_COMPLETE',len(norms),D.degree(),len(factors),time.monotonic()-st,flush=True)
