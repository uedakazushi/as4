"""Explicit rational two-parameter candidate family on the conditional A-axis branch.

This module verifies rank-six tensors, not coverage of all lambda3 candidates.
The generic regularity proof uses a known Koszul fiber and finite flat duals.
"""
import json
from pathlib import Path
from functools import lru_cache
from itertools import product
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
ROOT=Path(__file__).resolve().parents[1]
def build_family(verify_kernel=True):
 q,z=s.symbols('q s');K=s.QQ_I.frac_field(q,z);one=K.one;zero=K.zero;cf=K.from_sympy;qq=cf(q);ss=cf(z);r=(qq*(ss+1)+(ss-1)/qq)/2;T=(qq*(ss+1)-(ss-1)/qq)/2;assert T*T==r*r-ss*ss+1
 A2=-8*ss*ss*(r-ss-1)**2/((r-ss)*(ss+1));u=(T+r-ss-1)/(4*ss*(r-ss)*(r-ss-1));c=((r+1)*T-r*r-r*ss+2*r+2*ss*ss+ss-1)/(8*ss*(r-ss-1));h13=-one/4-(r-ss)*u/2;h3=r*(one+2*h13+2*c)/(ss+1);h10=-((r-2*ss+3)+4*(r+1)*h13+4*(r-2*ss+1)*c)/(4*(r+1));odd={2,3,4,5,7,8,9,10,13};values={0:one,1:r,6:ss,2:u,3:h3,4:2*c+one,5:c,7:-u,8:2*h10,9:h10+h13+c+one/4,10:h10,13:h13};D=build_model(verify_kernel,'simple3_lambda3');v=D['symbols'];R=D['ring'];RC,*_=ring(list(v),s.QQ_I)
 def evaluate(p,parity):
  ans=zero
  for mon,co in p.terms():
   od=sum(mon[j]for j in odd);assert od%2==parity;term=K.convert(co,p.ring.domain)*A2**((od-parity)//2)
   for j,e in enumerate(mon):
    if e:term*=values[j]**e
   ans+=term
  return ans
 @lru_cache(maxsize=2000)
 def entry(expr,parity):return evaluate(RC.from_expr(s.expand(expr)),parity)
 X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];C=D['matrix'];A=DM([[entry(C[j,k],0)for k in X]for j in X],(6,6),K);AI=A.inv().to_list();assert(A*DM(AI,(6,6),K)-DM.eye(6,K)).is_zero_matrix;BX=[[entry(C[j,k],1)for k in Y]for j in X];BY=[[entry(C[j,k],1)for k in X]for j in Y]
 def schur(j,k):return A2*sum((BY[j][a]*AI[a][b]*BX[b][k]for a in range(6)for b in range(6)if BY[j][a]and AI[a][b]and BX[b][k]),zero)
 for index,(j,k)in zip((11,12,14),((0,1),(0,2),(1,2))):
  assert s.expand(C[Y[j],Y[k]]-v[index])==0;values[index]=schur(j,k)
 # No high entry was evaluated before the unique high solutions were installed.
 for j,k in product(range(6),repeat=2):assert entry(C[Y[j],Y[k]],0)==schur(j,k)
 P=evaluate(D['pfaffian'],1);assert P and A2
 for name,parity in(('odd_quadratics',1),('even_quadratics',0)):
  data=json.loads((ROOT/'certificates/finite_three_simple_lambda3_saturation'/(name+'.json')).read_text())
  for p in data['quadratic_polynomials']:assert evaluate(R.from_expr(s.sympify(p,locals=dict(zip(map(str,v),v)))),parity)==zero
 WC=D['frame']*C*D['frame'].T;W=[]
 for j,k in product(range(16),repeat=2):
  count=sum(a==3 for a in(j//4,j%4,k//4,k%4));W.append(entry(WC[j,k],count%2)/A2**(count//2))
 ii=cf(s.I)
 for j in range(256):
  word=[j//64,j//16%4,j//4%4,j%4];left=word[1:]+word[:1];k=sum(a*4**(3-i)for i,a in enumerate(left));assert W[j]+ii*W[k]==zero
 RR=D['frame']*C[:,:6];relations=[]
 for j in range(16):
  row=[]
  for k in range(6):
   count=int(j//4==3)+int(j%4==3);colpar=int(k>=3);parity=(count+colpar)%2;row.append(entry(RR[j,k],parity)*A2**((parity-count-colpar)//2))
  relations.append(row)
 return {'field':K,'parameters':(q,z),'model':D,'original_r':r,'original_T':T,'odd_scale_squared':A2,'PfSS_over_odd_scale':P,'coordinates_over_odd_scale':values,'W_field':W,'relations_field':relations,'W':s.Matrix(16,16,[K.to_sympy(c)for c in W]),'relations':s.Matrix([[K.to_sympy(c)for c in row]for row in relations])}
