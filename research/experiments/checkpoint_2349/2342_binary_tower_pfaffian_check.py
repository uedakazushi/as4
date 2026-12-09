import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();t=s.Symbol('t',real=True);T=s.Symbol('T');TT=t*t;AA=TT*TT-25*TT+36;BB=TT*TT-23*TT+40;Delta=(TT-4)*(4*TT-7)
B=GaussianMultivariateFunctionField(t);H=NativeQuadraticFunctionField(B,B(Delta));muH=(-H(B(t*BB))+6*H.generator)/(4*H(B(AA)));S=H(B((TT-4)*(TT*TT-8*TT+10)/(2*AA)))+H(B(2*t*(TT-4)*(TT-8)/AA))*muH;F=NativeQuadraticFunctionField(H,S);mu=NativeQuadraticFraction(F,muH,H.zero);r=F.generator;basis=[F.one,mu,r,mu*r];odd={'v0','v7','v5Z','v10Z'}
old=json.load(open('work/2339_binary_coordinate_interpolation.json'))['proposal_coefficients_functions_T'];new=json.load(open('work/2340_binary_natural_coordinates.json'))['proposal']
def function(label,coeff):
 assert all(co is not None for co in coeff),label
 parity=[1,0,1,0]if label in odd else[0,1,0,1];out=F.zero
 for co,power,bb in zip(coeff,parity,basis):out+=F(B(s.sympify(co,locals={'T':T}).subs(T,TT)*t**power))*bb
 return out
f=function('Z3',new['Z3scaled']);assert f and f.norm().norm();print('TOWER_FIELD_DEFINED','SECONDS',time.monotonic()-start,flush=True)
class CubicField:
 def __init__(self,base,cube):
  self.base=base;self.cube=cube;self.zero=Cubic(self,(base.zero,)*3);self.one=Cubic(self,(base.one,base.zero,base.zero));self.generator=Cubic(self,(base.zero,base.one,base.zero))
 def __call__(self,value):
  if isinstance(value,Cubic):assert value.K is self;return value
  return Cubic(self,(self.base(value),self.base.zero,self.base.zero))
class Cubic:
 __slots__=('K','co')
 def __init__(self,K,co):self.K,self.co=K,tuple(co)
 def __bool__(self):return any(self.co)
 def __eq__(self,other):other=self.K(other);return self.co==other.co
 def __neg__(self):return Cubic(self.K,[-a for a in self.co])
 def __add__(self,other):other=self.K(other);return Cubic(self.K,[a+b for a,b in zip(self.co,other.co)])
 __radd__=__add__
 def __sub__(self,other):return self+-self.K(other)
 def __rsub__(self,other):return self.K(other)+-self
 def __mul__(self,other):
  other=self.K(other);out=[self.K.base.zero]*5
  for i,a in enumerate(self.co):
   if not a:continue
   for j,b in enumerate(other.co):
    if b:out[i+j]+=a*b
  for j in [4,3]:
   if out[j]:out[j-3]+=self.K.cube*out[j]
  return Cubic(self.K,out[:3])
 __rmul__=__mul__
 def __pow__(self,n):
  assert n>=0;out=self.K.one;base=self
  while n:
   if n%2:out=out*base
   n//=2
   if n:base=base*base
  return out
K=CubicField(F,f);Z=K.generator;assert Z**3==K(f);lambdaF=-F(B(TT-6))*(mu+F(B(t/4)))
u=[K.zero]*12
for j in [0,4,7]:u[j]=(Z**2)*K(function('v'+str(j),old['v'+str(j)]))
for j in [3,5,6,10]:u[j]=K(function('v'+str(j)+'Z',new['v'+str(j)+'Z']))
u[1]=Z*K((F.one-r)/4);u[2]=Z*K(lambdaF);u[8]=Z*K((3*r+F.one)/8);u[9]=Z*K(mu);u[11]=Z**2
rec=json.load(open('work/2325_binary_t_kernel.json'));N=[[s.sympify(co,locals={'t':t})for co in row]for row in rec['kernel']];C=[[K.zero]*12 for j in range(12)]
for row,(i,j)in zip(N,PAIRS):
 co=sum((u[col]*K(B(q))for col,q in enumerate(row)if q),K.zero);C[i][j]=co;C[j][i]=-co
print('ORIGINAL_PARAMETER_C_BUILT','SECONDS',time.monotonic()-start,flush=True)
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 if len(ix)==2:return C[ix[0]][ix[1]]
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));assert not P.co[1]and not P.co[2]and P.co[0];normP=P.co[0].norm().norm();assert normP;print('SS_PFAFFIAN_GENERIC_UNIT','SECONDS',time.monotonic()-start,flush=True)
verified=0
for j,k in itertools.combinations(range(6,12),2):
 value=pf(tuple(range(6))+(j,k));assert not value,('Nonzero original Pfaffian',j,k);verified+=1;print('ORIGINAL_GENERIC_BORDER_PFAFFIAN_PASS',j,k,'SECONDS',time.monotonic()-start,flush=True)
report={'status':'PASS','scope':'EXACT ORIGINAL GENERIC QQ(t) CYCLIC RANK6 FAMILY SUFFICIENCY ONLY; no generic/wholefibernecessity/Koszulclaimyet','border_pfaffians':verified,'coordinate_scale':'u=Z*v,avoidsallZinverse','tower':'h²=(t²-4)(4t²-7),mu=(-tB+6h)/(4A),r²=(T-4)*(T²-8T+10+4t(T-8)mu)/(2A),Z³=f','normP':str(s.factor(B.to_sympy(normP))),'normf':str(s.factor(B.to_sympy(f.norm().norm()))),'normS':str(s.factor(B.to_sympy(S.norm()))),'elapsed_seconds':time.monotonic()-start};Path('work/2342_binary_tower_pfaffian_check.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS GENERIC_ORIGINAL_BINARY_TOWER_RANK_SIX_FAMILY',report,flush=True)
