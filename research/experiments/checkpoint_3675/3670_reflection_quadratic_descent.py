from pathlib import Path
import json,time
from sympy import QQ
from sympy.polys.fields import field
from flint import fmpq_mpoly_ctx,fmpq_mpoly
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
D=json.load(open('work/3668_rotation_quotient_conics.json'));pc=fmpq_mpoly_ctx.get(('H','k','w','s','z'),ordering='lex')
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
print('MATRIX_READY',time.monotonic()-st,flush=True)
def mm(A,B):return[[sum((A[i][k]*B[k][j]for k in range(3)),Q2(0))for j in range(3)]for i in range(3)]
I=[[Q2(int(i==j))for j in range(3)]for i in range(3)];check=mm([[q.conjugate()for q in row]for row in M],M)
assert check==I,[[q.data()for q in row]for row in check]
print('EXACT_SEMILINEAR_INVOLUTION_PASS',time.monotonic()-st,flush=True)
def det(T):return T[0][0]*(T[1][1]*T[2][2]-T[1][2]*T[2][1])-T[0][1]*(T[1][0]*T[2][2]-T[1][2]*T[2][0])+T[0][2]*(T[1][0]*T[2][1]-T[1][1]*T[2][0])
N=[[I[i][j]+M[i][j]for j in range(3)]for i in range(3)];dn=det(N);method='I+M'
if not dn:
 weights=[Q2(1),kk,kk*kk];N=[[weights[i]*I[i][j]+weights[i].conjugate()*M[i][j]for j in range(3)]for i in range(3)];dn=det(N);method='diag(1,k,k2)+conjugate(diag)*M'
assert dn and mm([[q.conjugate()for q in row]for row in N],M)==N
out={'status':'EXACT_REFLECTION_MATRIX_AND_HILBERT90_DISCOVERY_NOT_YET_FULL_DESCENT_PROOF','base':['u','d','w'],'extension_relation':'k^2-d*k+u-d-1=0','H':'(d-k)/k','M':[[q.data()for q in row]for row in M],'N':[[q.data()for q in row]for row in N],'detN':dn.data(),'Hilbert90_method':method,'semilinear_involution_exact':True,'Hilbert90_identity_exact':True,'seconds':time.monotonic()-st};Path('work/3670_reflection_Hilbert90_report.json').write_text(json.dumps(out,indent=2)+'\n');print('HILBERT90_PASS',method,time.monotonic()-st,flush=True)
