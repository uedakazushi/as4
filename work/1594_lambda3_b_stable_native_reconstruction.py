import json,re,sympy as s
from pathlib import Path
from flint import nmod_mpoly,nmod_mpoly_ctx
prime=469762049;ii=19610091;ctx=nmod_mpoly_ctx.get(('q','s'),prime,ordering='lex');large=nmod_mpoly_ctx.get(('q','s','a','b','c'),prime,ordering='lex');zero=ctx.constant(0);one=ctx.constant(1)
class RF:
 def __init__(self,n,d=None):
  if isinstance(n,RF):self.n,self.d=n.n,n.d;return
  n=n if hasattr(n,'to_dict')else ctx.constant(n);d=one if d is None else d;assert d
  if not n:self.n,self.d=zero,one;return
  g=n.gcd(d);n=n//g;d=d//g;iv=pow(int(d.leading_coefficient()),-1,prime);self.n,self.d=n*iv,d*iv
 def __add__(self,o):
  o=RF(o);return RF(self.n*o.d+o.n*self.d,self.d*o.d)
 __radd__=__add__
 def __neg__(self):return RF(-self.n,self.d)
 def __sub__(self,o):return self+-RF(o)
 def __mul__(self,o):
  o=RF(o);return RF(self.n*o.n,self.d*o.d)
 __rmul__=__mul__
 def __truediv__(self,o):
  o=RF(o);return RF(self.n*o.d,self.d*o.n)
 def __pow__(self,p):return RF(self.n**p,self.d**p)
 def __bool__(self):return bool(self.n)
text=Path('work/1591_lambda3_b_stable_point_field.out').read_text();gs=[]
for line in text.splitlines():
 if not re.match(r'G\[\d+\]=',line):continue
 p=nmod_mpoly(line.split('=',1)[1],large);terms={}
 for mon,co in p.to_dict().items():
  outer=mon[2:];terms.setdefault(outer,{})[mon[:2]]=co
 gs.append({mon:RF(ctx.from_dict(pp))for mon,pp in terms.items()})
print('NATIVE_SOURCE_SHAPES',[list(g)for g in gs],flush=True)
C=-gs[0][0,0,0]/gs[0][0,0,1];g=gs[1];B1=-g[1,0,0]/g[0,1,0];B0=-(g[0,0,1]*C+g[0,0,0])/g[0,1,0]
quad=[RF(0)for _ in range(4)]
for (ma,mb,mc),co in gs[2].items():
 for k in range(mb+1):quad[ma+k]+=s.binomial(mb,k).__int__()*co*B1**k*B0**(mb-k)*C**mc
assert not quad[3] and quad[2];P=quad[1]/quad[2];Q=quad[0]/quad[2]
q,t=s.symbols('q s');cache={}
def gaussian(val):
 val=int(val)%prime
 if val in cache:return cache[val]
 if not val:return s.Integer(0)
 mat=s.Matrix([[prime,0,0],[-ii,1,0],[val,0,1]]).lll();choices=[]
 for x,y,d in mat.tolist():
  if d:choices.append((max(abs(x),abs(y),abs(d)),s.Rational(x,d)+s.I*s.Rational(y,d)))
 value=min(choices,key=lambda x:x[0])[1];cache[val]=value;return value

def lift(poly):return sum((gaussian(co)*q**mon[0]*t**mon[1]for mon,co in poly.to_dict().items()),s.Integer(0))
out={}
for name,co in [('c',C),('b_linear',B1),('b_constant',B0),('a_quadratic_linear',P),('a_quadratic_constant',Q)]:
 expr=s.factor(lift(co.n)/lift(co.d),extension=s.I);out[name]=s.sstr(expr);print('NATIVE_GAUSSIAN_CANDIDATE',name,'TERMS',len(co.n.to_dict()),len(co.d.to_dict()),'EXPR',expr,flush=True)
Path('work/1594_lambda3_b_stable_native_reconstruction_report.json').write_text(json.dumps({'scope':'ModularGaussianLLLguessesonly;MUSTverifyoverQQI(q,s).','coordinates':out},indent=2)+'\n')
