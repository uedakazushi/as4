from pathlib import Path
import sys,json,time,itertools,functools,inspect
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_full_candidates import verify_full_models
from first_I_resonant_fzero_uniform_Koszul import echelon,null,point_quadratic as template
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
text=inspect.getsource(template).replace('NativeQuadraticFunctionField(F,disc)','IteratedQuadraticAlgebra(F,disc)');exec(compile(text,'iterated_point_quadratic','exec'))
st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(B,2);h=K(B(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;x=alpha*h*h+(1+delta)/h;y=(1+alpha)*h+delta/h**2;rec=verify_full_models(Path.cwd())['models'][0]
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));af=decode(rec['f_square_in_full_rank2_s_algebra'],Et);assert full_norm(af.b);z0=-af.a/af.b;assert z0*z0==Et.square;fsquare=af.a-af.b*z0;assert full_norm(fsquare);F=IteratedQuadraticAlgebra(K,fsquare);Top=IteratedQuadraticAlgebra(Et,af);old=[decode(v,Top)for v in rec['V']];V=[F(v.a.a-v.a.b*z0)+F.generator*F(v.b.a-v.b.b*z0)for v in old];assert V[5]==F.generator and V[11]==F.one;Z=F.zero;family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
@functools.cache
def par(text):return sum((F(int(c.numerator))/int(c.denominator)*F(x)**int(a)*F(y)**int(b)for(a,b,t),c in fmpq_mpoly(text,pc).to_dict().items()if not t),Z)
C=[[Z]*12 for i in range(12)]
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[i][j]=sum((par(c)*v for c,v in zip(row,V)if c!='0'),Z);C[j][i]=-C[i][j]
half=F.one/2;L=[[Z]*12 for i in range(16)];sym=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-F.one)],[(11,half),(14,half)],[(15,F.one),(2,-half),(8,-half)],[(5,F.one),(10,F.one),(0,F(x)),(2,F(y)/2),(8,F(y)/2)]]
for col,entries in enumerate(sym):
 for row,c in entries:L[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):L[4*i+j][col]=F(S.I);L[4*j+i][col]=-F(S.I)
LC=[[sum((L[i][j]*C[j][k]for j in range(12)if L[i][j]and C[j][k]),Z)for k in range(12)]for i in range(16)];R=[[LC[i][j]for j in range(6)]for i in range(16)];W=[sum((LC[i][k]*L[j][k]for k in range(12)if LC[i][k]and L[j][k]),Z)for i in range(16)for j in range(16)];print('OTHER_S_ORIGINAL_MODEL_READY',time.monotonic()-st,flush=True)
# Exact invariant coefficients after f=h*eta and generator weights(0,2,2,1).
us=S.Symbol('u');BU=GaussianMultivariateFunctionField(us);KU=IteratedQuadraticAlgebra(BU,2)
def descend_leaf(v):
 def dp(poly):
  d=poly.to_dict();assert all(int(e[0])%3==0 for e in d),('NONINVARIANT_LEAF',str(v));return BU.context.from_dict({(int(e[0])//3,):c for e,c in d.items()})
 return GaussianMultivariateFraction(BU,dp(v.real),dp(v.imag),dp(v.den))
def descend_K(v):return NativeQuadraticFraction(KU,descend_leaf(v.a),descend_leaf(v.b))
FU=IteratedQuadraticAlgebra(KU,descend_K(F.square/h**2))
def descend_F(v,power):return NativeQuadraticFraction(FU,descend_K(v.a*h**power),descend_K(v.b*h**(power+1)))
gw=[0,2,2,1];fw=[2,1,0,0,2,1]
WU=[descend_F(v,-sum(gw[j]for j in [i//64,(i//16)%4,(i//4)%4,i%4]))for i,v in enumerate(W)]
RU=[[descend_F(R[4*i+j][col],-gw[i]-gw[j]-fw[col])for col in range(6)]for i in range(4)for j in range(4)]
W,R,F=WU,RU,FU
print('PASS_EXACT_WHOLE_TENSOR_AND_RELATION_BASIS_U_DESCENT',time.monotonic()-st,flush=True)

errors=[]
for chart in [0,3]:
 try:Q,psi,up,um=point_quadratic(F,R,chart);break
 except(AssertionError,ZeroDivisionError,StopIteration)as exc:errors.append([chart,type(exc).__name__,str(exc)])
else:raise AssertionError(('POINT_QUADRATIC_FAILED',errors))
print('OTHER_S_POINT_QUADRATIC_READY','collapsed',Q is F,time.monotonic()-st,flush=True)
def scalar(c,p):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def ev(v,at,im,roots,p):
 if isinstance(v,GaussianMultivariateFraction):return(scalar(v.real(at),p)+im*scalar(v.imag(at),p))*pow(scalar(v.den(at),p),-1,p)%p
 return(ev(v.a,at,im,roots[:-1],p)+roots[-1]*ev(v.b,at,im,roots[:-1],p))%p
embedding=None
for p in [1009,1033,1049,1097]:
 im=int(S.sqrt_mod(-1,p,all_roots=True)[0]);rm=int(S.sqrt_mod(2,p,all_roots=True)[0])
 for at in range(2,20):
  try:
   ff=S.sqrt_mod(ev(F.square,at,im,[rm],p),p,all_roots=True)
   if not ff:continue
   fm=int(ff[0]);roots=[rm,fm]
   if Q is not F:
    qq=S.sqrt_mod(ev(Q.square,at,im,roots,p),p,all_roots=True)
    if not qq:continue
    roots.append(int(qq[0]))
   for v in psi:ev(v,at,im,roots,p)
   embedding=[p,at,im,roots];break
  except(ZeroDivisionError,ValueError):continue
 if embedding:break
assert embedding;p,at,im,roots=embedding;sample=lambda v:ev(v,at,im,roots,p);print('OTHER_S_GOOD_SAMPLE',embedding,time.monotonic()-st,flush=True);RQ=[[Q(c)for c in row]for row in R]
def nextpoint(v):
 M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;v=ker[0];j=next(j for j in [chart,3-chart,1,2]if v[j]);return[c/v[j]for c in v]
points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[chart]for c in psi];v=first
for j in range(4):points.append(v);v=nextpoint(v)
assert v==first;distinct=len({tuple(sample(c)for c in row)for row in points});print('OTHER_S_PERIODIC_POINTS_READY',distinct,time.monotonic()-st,flush=True)
reference=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()}
def unit(v):
 if not full_norm(v):raise NonUnitPivotError('zero recursive norm in auxiliary algebra')
result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(reference['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
report={'status':'PASS_RESONANT_OTHER_S_GENERIC_EXPLICIT_FINITE_KOSZUL_FILTRATION','chart':chart,'collapsed_auxiliary_quad':Q is F,'embedding':embedding,'f_square':encode(F.square),'aux_square':None if Q is F else encode(Q.square),'points':[[encode(v)for v in row]for row in points],'finite_filtration':result,'norm_count':len(norms),'full_norms':[encode(full_norm(v))for v in norms],'seconds':time.monotonic()-st,'closed_uniformity_proved':False,'parameter':'u=h^3','generator_weights':[0,2,2,1],'eta_definition':'f/h'};Path('work/4938_resonant_other_s_u_finite_Koszul_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
