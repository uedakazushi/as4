from pathlib import Path
import json,gzip,struct,hashlib,subprocess,sympy as S
from fractions import Fraction
k,t=S.symbols('k tau');factors=[S.Poly(S.sympify(x,locals={'k':k,'tau':t}),k,t,domain='ZZ')for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];h=Path('work/7251_batch_inverse_independent_controls.py').read_text();exec(h[h.index('def encode('):h.index('raw=encode(')])
def decodepoint(path):
 with gzip.open(path,'rb')as f:b=f.read()
 at=0
 def read(n):
  nonlocal at
  x=b[at:at+n];at+=n;assert len(x)==n;return x
 def u32():return struct.unpack('<I',read(4))[0]
 def u64():return struct.unpack('<Q',read(8))[0]
 def text():return read(u32()).decode()
 assert u32()==0x41533458 and u32()==1;K=u32();T=u32();ns=u32();nt=u32();out={}
 for _ in range(ns+nt):
  key=u32();count=u32();out[key]={}
  for _ in range(count):
   word=u64();out[key][word]=Fraction(text())
 rows=[u64()for _ in range(u32())];assert at==len(b);return K,T,ns,nt,out,rows
def encode(cols,ns):
 out=bytearray(struct.pack('<4I',0x41533456,15,ns,len(cols)-ns))
 def text(x):
  b=str(x).encode();out.extend(struct.pack('<I',len(b)));out.extend(b)
 for key,col in cols:
  out.extend(struct.pack('<II',key,len(col)))
  for word,value in sorted(col.items()):
   num,den=S.fraction(S.cancel(value));pn=S.Poly(num,k,t,domain='QQ');pd=S.Poly(den,k,t,domain='QQ');e=[0]*15
   for i,F in enumerate(factors):
    while pd.total_degree()>0 and pd.rem(F).is_zero:pd=pd.exquo(F);e[i]-=1
    while pn.total_degree()>0 and pn.rem(F).is_zero:pn=pn.exquo(F);e[i]+=1
   assert pd.total_degree()==0
   D,integers=pn.clear_denoms();content,primitive=integers.primitive();q=S.cancel(content/D/pd.as_expr())
   if primitive.LC()<0:primitive=-primitive;q=-q
   out.extend(struct.pack('<Q',word));text(q);out.extend(struct.pack('<15q',*e));terms=primitive.terms();out.extend(struct.pack('<I',len(terms)))
   for (a,b),co in terms:out.extend(struct.pack('<I',a|(b<<8)));text(int(co))
 return bytes(out)
cols=[(10,{16:(k*k+t)/(k*(k-1)),256:(k-3)*(3*k-1)*(k+t)/t**2,4096:S.Rational(-3,7)}),(6000,{16:(k-5)*(k+t),256:(k*t+1)/(t-2)**2})];raw=encode(cols,1);Path('work/7347_exact_control_input.bin').write_bytes(raw);expected=hashlib.sha256(raw).hexdigest();prefix='work/7347_exact_control'
with open(prefix+'.txt','w')as log:subprocess.run(['work/7347_exact_rational_closed_point_matrix','work/7347_exact_control_input.bin',prefix,expected],stdout=log,stderr=subprocess.STDOUT,check=True)
K,T,ns,nt,out,rows=decodepoint(prefix+'.bin.gz');assert(K,T,ns,nt)==(5,7,1,1);assert rows==[16,256,4096]
for key,col in cols:
 for word,N in col.items():assert S.Rational(out[key].get(word,0))==S.cancel(N.subs({k:5,t:7})),(key,word)
assert 16 not in out[6000];Path('work/7347_exact_closed_point_independent_control.json').write_text(json.dumps(dict(status='PASS_EXACT_QQ_POINT_EVALUATION_INDEPENDENT_SYMPY_ALL_SOURCE_TARGET_VALUES_NEGATIVE_KNOWN_UNIT_POWERS_AND_ZERO_SPECIALIZATION',all_values_checked=True,whole_input_raw_sha_checked=True),indent=2)+'\n');print('PASS_EXACT_CLOSED_POINT_SYMPY_CONTROL')
