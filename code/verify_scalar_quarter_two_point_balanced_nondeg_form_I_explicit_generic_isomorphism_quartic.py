"""Exact QQ derivation of a primitive quartic for generic constructed AS classes.
Rebuilds conics and reflection from original input. No work/ or modular data.
The invariant-field and generic irreducibility arguments are in the proof.
"""
from pathlib import Path
import json,hashlib,time
from sympy import QQ
from sympy.polys.fields import field
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_explicit_generic_isomorphism_quartic';ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for dep in inp['dependencies']:assert hashlib.sha256((ROOT/dep['path']).read_bytes()).hexdigest()==dep['sha256']
D=json.loads((ROOT/inp['dependencies'][0]['path']).read_text())
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');rotctx=fmpq_mpoly_ctx.get(('H','k','w','s','z'),ordering='lex');H,k,w,s,z=rotctx.gens();zero=rotctx.constant(0)
def convert(q,aux=False,hshift=0,tshift=0):
 terms=[]
 for ex,c in q.to_dict().items():
  if aux:ha,sa,fa,xa,ya,ta=ex
  else:sa,fa,ha,ya,ta=ex;xa=0
  eh=ha+ya+fa-xa+hshift;et=ta-fa+tshift;assert eh%3==0 and et%2==0,(ex,eh,et)
  terms.append((eh//3,et//2,c*rotctx.constant(1)*s**sa*z**fa*(1+k*H)**xa*(1+k)**ya))
 dh=max(0,-min(a for a,b,q in terms));dw=max(0,-min(b for a,b,q in terms));out=sum((q*H**(a+dh)*w**(b+dw)for a,b,q in terms),zero);return out,H**dh*w**dw
conics=[]
for j,power in enumerate([2,3]):
 num,den=convert(fmpq_mpoly(D['quadrics'][j],qc),hshift=-power,tshift=2);assert den==1;conics.append(num)
Delta,dd=convert(fmpq_mpoly(D['auxiliary_denominator'],ac),aux=True,hshift=-1);assert dd==1;A=(1+k)*(1+k*H)-w+1;assert Delta==-H*A*(k+2)/30
U,Ud=convert(fmpq_mpoly(D['auxiliary_numerators'][0],ac),aux=True,hshift=-2);G,Gd=convert(fmpq_mpoly(D['auxiliary_numerators'][1],ac),aux=True,hshift=-1,tshift=1)
JA,JAd=convert(fmpq_mpoly(D['auxiliary_numerators'][2],ac),aux=True,tshift=1)

ROT={'quadrics':[str(v)for v in conics],'Delta_over_h':str(Delta),'U_numerator':str(U),'U_extra_monomial_denominator':str(Ud),'G_numerator':str(G),'G_extra_monomial_denominator':str(Gd),'J_numerator':str(JA),'J_extra_monomial_denominator':str(JAd)}
st=time.monotonic();K,u,d,w=field('u,d,w',QQ);C0=u-d-1
class Q2:
 def __init__(self,a=0,b=0):self.a=K(a);self.b=K(b)
 def __add__(self,o):
  o=coerce(o);return Q2(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return Q2(-self.a,-self.b)
 def __sub__(self,o):return self+-coerce(o)
 def __rsub__(self,o):return coerce(o)+-self
 def __mul__(self,o):
  o=coerce(o);return Q2(self.a*o.a-C0*self.b*o.b,self.a*o.b+self.b*o.a+d*self.b*o.b)
 __rmul__=__mul__
 def conjugate(self):return Q2(self.a+d*self.b,-self.b)
 def inverse(self):
  n=self.a*self.a+d*self.a*self.b+C0*self.b*self.b;assert n;return Q2((self.a+d*self.b)/n,-self.b/n)
 def __truediv__(self,o):return self*coerce(o).inverse()
 def __rtruediv__(self,o):return coerce(o)*self.inverse()
 def __pow__(self,n):
  n=int(n)
  if n<0:return self.inverse()**(-n)
  z=Q2(1);a=self
  while n:
   if n%2:z=z*a
   a=a*a;n//=2
  return z
 def __bool__(self):return bool(self.a or self.b)
 def __eq__(self,o):
  o=coerce(o);return self.a==o.a and self.b==o.b
 def data(self):return [str(self.a),str(self.b)]
def coerce(q):return q if isinstance(q,Q2)else Q2(q)
kk=Q2(0,1);HH=kk.conjugate()/kk;WW=Q2(w);UU=Q2(u);DD=Q2(d)
assert kk*kk-DD*kk+Q2(C0)==0 and HH*HH.conjugate()==1
assert (1+kk)*(1+kk*HH)==UU and kk*(HH+1)==DD
D=ROT;pc=fmpq_mpoly_ctx.get(('H','k','w','s','z'),ordering='lex')
powers=[[a**j for j in range(9)]for a in[HH,kk,WW]]
def coeffs(text):
 out={}
 for m,c in fmpq_mpoly(text,pc).to_dict().items():
  a=Q2(K(int(c.numerator))/int(c.denominator))
  for i in range(3):a=a*powers[i][m[i]]
  ex=m[3:];out[ex]=out.get(ex,Q2(0))+a
 return out
def scalar(text):
 out=coeffs(text);assert set(out)<= {(0,0)};return out.get((0,0),Q2(0))
D0=scalar(D['Delta_over_h']);A=UU-WW+1
assert D0==-HH*A*(kk+2)/30
bases=[(1,0),(0,1),(0,0)]
def linear(num,extra='1'):
 cs=coeffs(num);assert set(cs)<=set(bases);den=D0*scalar(extra);return[cs.get(e,Q2(0))/den for e in bases]
UL=linear(D['U_numerator'],D['U_extra_monomial_denominator']);GL=linear(D['G_numerator'],D['G_extra_monomial_denominator']);JL=linear(D['J_numerator'],D['J_extra_monomial_denominator']);S=[Q2(1),Q2(0),Q2(0)];Z=[Q2(0),Q2(1),Q2(0)];ONE=[Q2(0),Q2(0),Q2(1)]
def sc(a,L):return[coerce(a)*q for q in L]
def add(*ls):return[sum((L[j]for L in ls),Q2(0))for j in range(3)]
V1=sc(2,add(sc(kk-1,S),sc(-1,Z),UL));V3=add(sc(kk-1,S),sc(-2,UL));V6=add(Z,sc(-1,UL))
T0=sc(-1/A,add(sc(2*HH*(1+kk)*WW,V1),sc(-(1+kk*HH)*WW,V3),sc((UU-4)*WW,S),sc(-4*(1+kk*HH),Z),sc(2*(1+kk*HH)*WW,V6),sc(2*UU-2*WW+6,GL),sc(4*HH*(1+kk)*WW,UL),sc(-4*(1+kk),JL),sc(-2*WW,ONE)))
WL=add(sc(-Q2(1)/2,T0),sc(-1,GL));ZL=add(sc(1+1/HH+(2*kk-kk*kk)*HH,S),sc(2*(1+kk*HH),Z),sc(-2*(2+kk*HH),UL));M=[add(S,Z),WL,ZL]

def mm(A,B):return[[sum((A[i][k]*B[k][j]for k in range(3)),Q2(0))for j in range(3)]for i in range(3)]
I=[[Q2(int(i==j))for j in range(3)]for i in range(3)];check=mm([[q.conjugate()for q in row]for row in M],M)
assert check==I,[[q.data()for q in row]for row in check]

def det(T):return T[0][0]*(T[1][1]*T[2][2]-T[1][2]*T[2][1])-T[0][1]*(T[1][0]*T[2][2]-T[1][2]*T[2][0])+T[0][2]*(T[1][0]*T[2][1]-T[1][1]*T[2][0])
N=[[I[i][j]+M[i][j]for j in range(3)]for i in range(3)];dn=det(N);method='I+M'
if not dn:
 weights=[Q2(1),kk,Q2(1)];N=[[weights[i]*I[i][j]+weights[i].conjugate()*M[i][j]for j in range(3)]for i in range(3)];dn=det(N);method='diag(1,k,1)+conjugate(diag)*M'
assert dn and mm([[q.conjugate()for q in row]for row in N],M)==N
eps=2*kk-DD
assert eps.conjugate()==-eps and eps*eps==Q2((d+2)**2-4*u)
def trim(a):
 while len(a)>1 and not a[-1]:a.pop()
 return a
def padd(a,b):return trim([(a[i]if i<len(a)else Q2(0))+(b[i]if i<len(b)else Q2(0))for i in range(max(len(a),len(b)))])
def pscale(a,c):return trim([q*c for q in a])
def pmul(a,b):
 z=[Q2(0)for _ in range(len(a)+len(b)-1)]
 for i,q in enumerate(a):
  for j,r in enumerate(b):z[i+j]=z[i+j]+q*r
 return trim(z)
sl=[eps,Q2(-1)];zl=[Q2(0),Q2(2)];trip=[]
for text in D['quadrics']:
 cs=coeffs(text);A=padd(padd(pscale(pmul(sl,sl),cs.get((2,0),Q2(0))),pscale(pmul(sl,zl),cs.get((1,1),Q2(0)))),pscale(pmul(zl,zl),cs.get((0,2),Q2(0))));B=padd(pscale(sl,cs.get((1,0),Q2(0))),pscale(zl,cs.get((0,1),Q2(0))));C=cs.get((0,0),Q2(0));trip.append((A,B,C))
A1,B1,C1=trip[0];A2,B2,C2=trip[1];assert C2==0
raw=padd(padd(pmul(pmul(B2,B2),A1),pscale(pmul(pmul(B2,B1),A2),Q2(-1))),pscale(pmul(A2,A2),C1));assert len(raw)==5 and raw[4]
monic=[q/raw[4]for q in raw];assert all(not q.b for q in monic)
a0,a1,a2=A2;b0,b1=B2;res=a2*b0*b0-a1*b0*b1+a0*b1*b1;assert res

cc=u-d-1;rho=4*cc-d*d;beta=2*cc-d*(w-2);Gamma=8*cc*(cc-d)*(w-4)-beta*beta;Sigma=beta*beta+8*cc*(d-4)*(w-4);Pi=4*cc*cc*(w-3)-4*cc*d*(3*w-10)-8*cc*(w-2)*(w-4)+d*d*(3*w*w-12*w+4)
expected=[-w*w*rho*rho*Sigma/((w-4)**2*Gamma),-4*w*w*beta*rho*rho/((w-4)*Gamma),2*w*rho*Pi/((w-4)*Gamma),4*w*beta*rho/Gamma,K(1)]
assert [a.a for a in monic]==expected and WL==[Q2(0),Q2(-1),Q2(0)]
assert C1==WW/2
# A nonzero exact resultant permits rational reconstruction of s,z from lambda.
assert res and raw[4]
# Read the compact input formulas as polynomials and compare their full coefficients.
ic=fmpq_mpoly_ctx.get(('u','d','w','c','rho','L','Gamma','Sigma','Pi','l'),ordering='lex');vals=[u,d,w,cc,rho,beta,Gamma,Sigma,Pi]
def input_coefficients(text):
 out=[K(0)for _ in range(5)]
 for mon,co in fmpq_mpoly(text,ic).to_dict().items():
  val=K(int(co.numerator))/int(co.denominator)
  for j in range(9):val*=vals[j]**int(mon[j])
  assert mon[9]<5;out[mon[9]]+=val
 return out
for key,val in zip(['c','rho','L','Gamma','Sigma','Pi'],vals[3:]):assert input_coefficients(inp[key])==[val,K(0),K(0),K(0),K(0)]
ics=input_coefficients(inp['polynomial']);assert ics[-1] and [a/ics[-1]for a in ics]==expected
report={'status':'PASS_FIRST_FORM_EXPLICIT_PRIMITIVE_GENERIC_ISOMORPHISM_QUARTIC','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'computation_status':'passed','audit_status':'pending','novelty_status':'unsearched','original_two_quadrics_rotation_quotient_terms':[len(a.to_dict())for a in conics],'fresh_original_auxiliary_reflection_matrix_exact':True,'semilinear_involution_exact':True,'reflection_upper_coordinates':['s+z','-z'],'primitive_element_invariant':'lambda=(2*k-d)*z/(2*s+z)','all_five_normalized_eliminant_coefficients_in_base':True,'compact_quartic_coefficients_exact':True,'A2_B2_resultant_nonzero_exact':True,'A2_B2_resultant_pair':res.data(),'raw_quartic_leading_coefficient_pair':raw[4].data(),'generic_AS_class_field':'K(u,d,w)[lambda]/(compact quartic)','generic_degree':4,'generic_monodromy':'S4','generic_complete_isomorphism_invariants':['u','d','w','lambda'],'argument':'Fresh rotation-invariant conics plus actual reflection give lambda invariant. Substitute s=(eps-lambda)T,z=2lambda*T. The second conic has no constant; nonzero resultant of its quadratic and linear lambda parts forces the quadratic denominator nonzero in the known degree4 field. Hence T=-B2/A2 reconstructs s,z from lambda. The first conic yields the exact quartic; after monic normalization all coefficients lie in B. It generates the known invariant field E of degree4, and its geometric monodromy is S4.','limitations':['Geometric generic constructed fixed-sign family only.','No ambient candidate exhaustion, all-closed AS regularity, or special-isomorphism classification.','Independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
