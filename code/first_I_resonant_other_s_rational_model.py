"""Fresh original other-s candidate, invariant descent and rational conic model."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_full_candidates import verify_full_models

def construct_rational_model(root,literals):
 st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(B,2);h=K(B(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;x=alpha*h*h+(1+delta)/h;y=(1+alpha)*h+delta/h**2;rec=verify_full_models(root)['models'][0]
 def decode(v,F):
  if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
  return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
 Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));af=decode(rec['f_square_in_full_rank2_s_algebra'],Et);assert full_norm(af.b);z0=-af.a/af.b;assert z0*z0==Et.square;fsquare=af.a-af.b*z0;assert full_norm(fsquare);F=IteratedQuadraticAlgebra(K,fsquare);Top=IteratedQuadraticAlgebra(Et,af);old=[decode(v,Top)for v in rec['V']];V=[F(v.a.a-v.a.b*z0)+F.generator*F(v.b.a-v.b.b*z0)for v in old];assert V[5]==F.generator and V[11]==F.one;Z=F.zero;family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'))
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
 
 oldF=F;oldKU=KU;oldBU=BU;u=KU(BU(us));rr=KU.generator;CC=(835-592*rr)/2116;kappa=(40*rr-57)/7;DD=u**3+(209-156*rr)/46*u**2+(-1614+1140*rr)/46*u+(-3281+2320*rr)/46
 assert oldF.square==u*u*CC*(u-1)*(u-kappa)/(DD*DD)
 zs=S.Symbol('z');BZ=GaussianMultivariateFunctionField(zs);KZ=IteratedQuadraticAlgebra(BZ,2);z=KZ(BZ(zs));rz=KZ.generator;CZ=(835-592*rz)/2116;kZ=(40*rz-57)/7;UZ=(z*z-CZ*kZ)/(z*z-CZ);DZ=UZ**3+(209-156*rz)/46*UZ**2+(-1614+1140*rz)/46*UZ+(-3281+2320*rz)/46;eta=UZ*(UZ-1)*z/DZ
 @functools.cache
 def polynomial(text):return sum((KZ(int(c.numerator))/int(c.denominator)*UZ**int(e[0])for e,c in fmpq_mpoly(text,BU.context).to_dict().items()),KZ.zero)
 def eb(v):return(polynomial(str(v.real))+KZ(S.I)*polynomial(str(v.imag)))/polynomial(str(v.den))
 def ek(v):return eb(v.a)+rz*eb(v.b)
 def ef(v):return ek(v.a)+eta*ek(v.b)
 assert eta*eta==ek(oldF.square)and eta*DZ/(UZ*(UZ-1))==z
 WZ=[ef(v)for v in W];RZ=[[ef(v)for v in row]for row in R];c=(256*rz-192)/23;b=(3819-2700*rz)/2116;assert full_norm(c*b);QZ=IteratedQuadraticAlgebra(KZ,c*z*(z*z-b));assert QZ.square==decode(literals['auxiliary_square'],KZ);points=[[decode(v,QZ)for v in row]for row in literals['points']];assert len(points)==6 and all(len(row)==4 for row in points)
 for current,nxt in [(0,0),(1,1),(2,3),(3,4),(4,5),(5,2)]:
  for column in range(6):assert not sum((QZ(RZ[4*i+j][column])*points[nxt][i]*points[current][j]for i in range(4)for j in range(4)),QZ.zero)
 print('PASS_FRESH_ORIGINAL_OTHER_S_MODEL_U_DESCENT_CONIC_PULLBACK_AND_ALL_POINT_CYCLES',time.monotonic()-st,flush=True)
 return {'B':BZ,'F':KZ,'Q':QZ,'W':WZ,'R':RZ,'points':points,'u':UZ,'eta':eta,'model_seconds':time.monotonic()-st}
