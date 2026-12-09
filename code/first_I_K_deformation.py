"""Exact K-deformation candidates, K special fiber, and actual normalizer actions.

Generic AS is proved by a DVR lifting argument in the pinned manuscript.
This verifier does not assert all closed fibers are AS.
"""
def build_K_deformation(root):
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
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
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
 reflection=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));raw=[sum((param(q)*v for q,v in zip(row,V)),F.zero)for row in reflection['reflection_T']]
 assert hinv(X)==Y and hinv(Y)==X
 assert all(a==-H*hinv(v)for a,v in zip(raw,V))
 def enc(v):
  if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return[enc(v.a),enc(v.b)]
 from first_I_tzero_Szero_K_geometry import build_Szero_K_tensors
 old=build_Szero_K_tensors(root)
 def conv(v):
  if isinstance(v,GaussianMultivariateFraction):
   lift=lambda q:K.context.from_dict({(int(ex[0]),0):co for ex,co in q.to_dict().items()})
   return GaussianMultivariateFraction(K,lift(v.real),lift(v.imag),lift(v.den),False)
  return F(conv(v.a))+eps*F(conv(v.b))
 assert all(-spec(v)/spec(C)==conv(w)for v,w in zip(V,old['V']))
 Brec=(H*H*Y-U)/(U+1);assert Brec==bb;Zrec=(12*Brec-4-2*T*T)/(4*(Brec-1));assert Zrec==Z
 Delta=X*X*Y*Y-4*X**3-4*Y**3+18*X*Y-27;Disc=(Z-2)**4*(U+1)**2-64*U*(Z-3)**2
 assert Delta==(Z*Z-8)**2*(U+1)**2*Disc/(256*U*U*(Z-3)**4)
 
 return locals()

from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly

def verify_general_firstI_tensor_actions(root):
 st=time.monotonic();names=('x','y','t')+tuple('V'+str(j)for j in range(12));ctx=fmpq_mpoly_ctx.get(names,ordering='lex');x,y,t,*V=ctx.gens();z=ctx.constant(0);o=ctx.constant(1)
 def param(s):return fmpq_mpoly(s.replace('**','^'),ctx)
 family=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));N=[[param(s)for s in row]for row in family['global_kernel_numerator']];pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in family['compact_free_rows']]
 for (i,j),row in zip(pairs,N):
  for k,p in enumerate(row):assert all((2*ex[0]+4*ex[1]+3*ex[2]+vc[k])%6==(fw[i]+fw[j])%6 for ex in p.monoms())
 C=[[z for _ in range(12)]for _ in range(12)]
 for (i,j),row in zip(pairs,N):C[i][j]=sum((a*b for a,b in zip(row,V)),z);C[j][i]=-C[i][j]
 ss=[[z]*6 for _ in range(16)];kk=[[z]*6 for _ in range(16)]
 for n,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]]):
  for at,a in entries:ss[at][n]=a
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=o;kk[4*b+a][n]=-o
 gw=[0,5,2,1]
 for row in range(16):
  a,b=divmod(row,4)
  for j in range(6):
   for co,weight in[(ss[row][j],fw[j]),(kk[row][j],fw[j+6])]:assert all((2*ex[0]+4*ex[1]+3*ex[2]+weight)%6==(gw[a]+gw[b])%6 for ex in co.monoms())
 WR=[];WI=[]
 for row,col in itertools.product(range(16),repeat=2):
  re=z;im=z
  for i,j in itertools.product(range(6),repeat=2):
   re+=ss[row][i]*C[i][j]*ss[col][j]-kk[row][i]*C[i+6][j+6]*kk[col][j]
   im+=ss[row][i]*C[i][j+6]*kk[col][j]+kk[row][i]*C[i+6][j]*ss[col][j]
  WR.append(re);WI.append(im)
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));TV=[sum((param(s)*v for s,v in zip(row,V)),z)for row in ref['reflection_T']];sub=[y,x,t,*TV]
 for a,b,c,d in itertools.product(range(4),repeat=4):
  j=64*a+16*b+4*c+d;k=64*(3-a)+16*(3-b)+4*(3-c)+3-d
  assert WR[j].compose(*sub)==WR[k]and WI[j].compose(*sub)==WI[k]
 from functools import cache
 @cache
 def pf(ix):
  if not ix:return o
  return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
 P=pf(tuple(range(6)));assert P.compose(*sub)==P
 assert all(p.compose(*sub)==v for p,v in zip(TV,V))
 assert all(N[row][j]==ctx.constant(int(i==j))for i,row in enumerate(family['compact_free_rows'])for j in range(12))
 assert all((2*ex[0]+4*ex[1]+3*ex[2]+sum(w*e for w,e in zip(vc,ex[3:])))%6==3 for ex in P.monoms())

 return True

def verify_K_deformation(root):
 st=time.monotonic();m=build_K_deformation(root)
 assert verify_general_firstI_tensor_actions(root)
 return {'status':'PASS_K_DEFORMATION_ALL_CLOSED_CANDIDATES_GENERIC_AS_AND_CONDITIONAL_FULL_ISOMORPHISMS','all15_original_border_Pfaffians_zero':True,'all3_original_linear_conditions_zero':True,'exact_P_factorization':True,'all12_K_seed_coordinates_equal':True,'all12_actual_D_J_parameter_actions':True,'all256_original_general_parameter_tensor_actions':True,'rational_zeta_recovery':True,'exact_cubic_discriminant_identity':True,'generic_AS_proof':'DVR lifting from the pinned all-closed K theorem; each internal bar degree separately','AS_members_full_isomorphism_iff':'same zeta, u prime equals u or 1/u, for a fixed epsilon choice','AS_members_automorphisms':'Gm','all_closed_AS_sufficiency_proved':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
