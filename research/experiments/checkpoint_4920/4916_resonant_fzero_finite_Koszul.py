from pathlib import Path
import ast,sys,time,json,itertools
import sympy as S
from flint import fmpq_poly
sys.path.insert(0,str(Path('code').resolve()))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from apolar_finite_filtration_basis_trace import certify
src=Path('work/4629_candidate_finite_filtration.py').read_text();tree=ast.parse(src)
for node in tree.body:
 if isinstance(node,ast.FunctionDef) and node.name in ['echelon','null','point_quadratic']:
  text=ast.get_source_segment(src,node).replace('F(ii)','F(F.base(S.I))')
  text=text.replace('Q=NativeQuadraticFunctionField(F,b*b-4*c);assert Q.square\n q=(-Q(b)+Q.generator)/2',"disc=b*b-4*c;Q=NativeQuadraticFunctionField(F,disc) if disc else F\n q=(-Q(b)+Q.generator)/2 if disc else -b/2")
  exec(compile(text,'extracted_'+node.name,'exec'))
st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);F=NativeQuadraticFunctionField(B,2);h=F(B(hs));r=F.generator;model=build_candidate(Path.cwd(),F,h,r);original=original_tensors(model,F)[0];R=original['relation_frame'];W=original['tensor'];print('ORIGINAL_FZERO_MODEL_READY',time.monotonic()-st,flush=True)
errors=[]
for chart in [0,3]:
 try:Q,psi,up,um=point_quadratic(F,R,chart);break
 except (AssertionError,StopIteration,ZeroDivisionError) as exc:errors.append([chart,type(exc).__name__,str(exc)])
else:raise AssertionError(('NO_POINT_CHART',errors))
print('POINT_QUADRATIC_READY','collapsed',Q is F,time.monotonic()-st,flush=True)
p=1009;im=int(S.sqrt_mod(-1,p,all_roots=True)[0]);rm=int(S.sqrt_mod(2,p,all_roots=True)[0])
def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def leaf(v,at):return (scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
def ksample(v,at):return(leaf(v.a,at)+rm*leaf(v.b,at))%p
for at in range(2,30):
 try:
  if Q is F:qm=0;sample=lambda v:ksample(v,at)
  else:
   qs=S.sqrt_mod(ksample(Q.square,at),p,all_roots=True)
   if not qs:continue
   qm=int(qs[0]);sample=lambda v:(ksample(v.a,at)+qm*ksample(v.b,at))%p
  assert sample(Q(model['P']));assert all(sample(v) or True for v in psi);break
 except (ZeroDivisionError,ValueError):continue
else:raise AssertionError('NO_SAMPLE')
RQ=[[Q(c)for c in row]for row in R]
def nextpoint(v):
 M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;pnt=ker[0];j=next(j for j in [chart,3-chart,1,2]if pnt[j]);return[c/pnt[j]for c in pnt]
points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[chart]for c in psi];v=first
for j in range(4):points.append(v);v=nextpoint(v)
assert v==first;print('CYCLE_EXACT_DISTINCT',sum(not any(point==old for old in points[:j])for j,point in enumerate(points)),'SAMPLED',[list(map(sample,point))for point in points],flush=True);assert points[2]==points[4] and points[3]==points[5];assert len({tuple(sample(c)for c in point)for point in points})==4
print('FOUR_DISTINCT_POINTS_TWO_PERIODIC_READY',time.monotonic()-st,flush=True)
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()};result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
report={'status':'PASS_GENERIC_RESONANT_FZERO_EXPLICIT_FINITE_KOSZUL_FILTRATION','chart':chart,'collapsed_auxiliary_quadratic':Q is F,'embedding':[p,im,rm,at,qm],'auxiliary_square':None if Q is F else encode(Q.square),'points':[[encode(v)for v in row]for row in points],'filtration':result,'norm_count':len(norms),'full_pivot_norms':[encode(full_norm(v))for v in norms],'seconds':time.monotonic()-st,'uniform_closed_fiber_AS_proved':False}
Path('work/4916_resonant_fzero_finite_Koszul_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
