from pathlib import Path
import sys,json,time,functools,itertools
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
st=time.monotonic();hs,zs=S.symbols('h zeta');K=GaussianMultivariateFunctionField(hs,zs);F=IteratedQuadraticAlgebra(K,2);eps=F.generator;H,Z=F(K(hs)),F(K(zs));U=H**3;T=eps*Z/2
bb=(Z-2)**2/(4*(3-Z));aa=bb+1;Y=(aa*U+bb)/(H*H);X=(bb*U+aa)/H
C=eps*(-(U+1)*Z**3+(2-6*U)*Z**2+(32*U+8)*Z-16*(U+1))/(16*H*H*(Z-3));sv=T;fv=-2*H;pv=F(-4);jv=(Z*Z*(1-U)-8)/(4*H)
wv=(H*Y*Y-4*U-3)*sv-2*H*(H+Y)*C+T*fv*(2*H*Y-H*H-1/H)
V=[F.zero]*12;V[1]=2*H*((Y-2*H)*sv-C);V[3]=(Y-2*H)*sv+2*C-2*T*fv;V[4]=sv;V[5]=fv;V[6]=C;V[8]=H*(T*fv-C);V[9]=jv;V[11]=wv
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
@functools.cache
def param(text):
 return sum((F(K(S.Rational(int(co.numerator),int(co.denominator))))*X**int(a)*Y**int(b)*T**int(c)for(a,b,c),co in fmpq_mpoly(text,pc).to_dict().items()),F.zero)
rows=[[param(s)for s in row]for row in ref['linear_rows']];rest=sum((a*v for k,(a,v)in enumerate(zip(rows[0],V))if k not in[0,7]),F.zero);V[7]=-(rows[0][0]*pv+rest)/4;V[0]=pv-2*V[7];V[2]=-3*sum((a*v for k,(a,v)in enumerate(zip(rows[1],V))if k!=2),F.zero)/2;V[10]=-sum((a*v for k,(a,v)in enumerate(zip(rows[2],V))if k!=10),F.zero)
assert all(not sum((a*v for a,v in zip(row,V)),F.zero)for row in rows)
CC=[[F.zero]*12 for _ in range(12)]
for(a,b),row in zip(itertools.combinations(range(12),2),ref['global_kernel_numerator']):CC[a][b]=sum((param(q)*v for q,v in zip(row,V)),F.zero);CC[b][a]=-CC[a][b]
@functools.cache
def pf(ix):
 if not ix:return F.one
 return sum(((-1)**(j+1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P==eps*(Z*Z-8)**4*(U-1)*(U+1)**2/(64*U*(Z-3)**2)
assert all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2));assert X==1/H+Y*H-H*H
# All coefficient functions are regular at zeta=0, and recover the K boundary.
def spec(v):
 if isinstance(v,GaussianMultivariateFraction):
  sub=lambda q:K.context.from_dict({ex:co for ex,co in q.to_dict().items()if ex[1]==0})
  return GaussianMultivariateFraction(K,sub(v.real),sub(v.imag),sub(v.den))
 return F(spec(v.a))+eps*F(spec(v.b))
assert spec(C)==eps*(U+1)/(3*H*H);assert spec(Y)==(4*U+1)/(3*H*H)and spec(X)==(U+4)/(3*H)
assert spec(P)==64*eps*(U-1)*(U+1)**2/(9*U)
# Exact tensor weights for D(q) and direct original reflection action.
vc=[0,5,2,1,3,4,1,0,5,2,4,3]
def weight(v,expected):
 for component,shift in [(v.a,0),(v.b,3)]:
  if not component:continue
  for poly in [component.real,component.imag]:
   if not poly:continue
   dw={(4*int(ex[0]))%6 for ex in component.den.monoms()};assert len(dw)==1
   assert all((4*int(ex[0])+shift-next(iter(dw)))%6==expected%6 for ex in poly.monoms())
for v,w in zip(V,vc):weight(v,w)
def hinv(v):
 if isinstance(v,GaussianMultivariateFraction):
  def pol(q):return sum((F(K(S.Rational(int(co.numerator),int(co.denominator))))*H**(-int(ex[0]))*Z**int(ex[1])for ex,co in q.to_dict().items()),F.zero)
  return(pol(v.real)+F(K(S.I))*pol(v.imag))/pol(v.den)
 return hinv(v.a)+eps*hinv(v.b)
reflection=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));raw=[sum((param(q)*v for q,v in zip(row,V)),F.zero)for row in reflection['reflection_T']]
assert hinv(X)==Y and hinv(Y)==X
assert all(a==-H*hinv(v)for a,v in zip(raw,V))
def enc(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[enc(v.a),enc(v.b)]
out={'status':'PASS_EXACT_K_DEFORMATION_TWO_PARAMETER_CANDIDATES_AND_FULL_ACTIONS','parameters':['h','zeta'],'epsilon_square':2,'t':'epsilon*zeta/2','x':enc(X),'y':enc(Y),'C':enc(C),'V':list(map(enc,V)),'P':enc(P),'P_closed_nonzero_conditions':['h!=0','zeta!=3','zeta²!=8','h³!=1,-1'],'K_seed_at_zeta_zero_exact':True,'actual_J_parameter_action':'h->1/h,zeta unchanged,epsilon unchanged','J_tensor_scale':'-h','actual_D_parameter_action':'h->q4h,zeta unchanged,epsilon->q3epsilon,q6=1','D_tensor_scale':'1','generic_AS_proof_needed':'DVRbarliftingfromallclosedKseed742; no allclosedASclaimyet','seconds':time.monotonic()-st};Path('work/5504_reparametrized_K_deformation_model.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
