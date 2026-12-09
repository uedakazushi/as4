from pathlib import Path
import json,time,sys,itertools,collections
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_rational_function import GaussianRationalFunctionField,GaussianFraction
st=time.monotonic();K=GaussianRationalFunctionField(None);z=K.zero;o=K.one
class E:
 __slots__=('a','b')
 def __init__(self,a=0,b=0):self.a=K(a);self.b=K(b)
 def __bool__(self):return bool(self.a or self.b)
 def __eq__(self,c):c=coerce(c);return self.a==c.a and self.b==c.b
 def __neg__(self):return E(-self.a,-self.b)
 def __add__(self,c):
  c=coerce(c);return E(self.a+c.a,self.b+c.b)
 __radd__=__add__
 def __sub__(self,c):return self+-coerce(c)
 def __rsub__(self,c):return coerce(c)+-self
 def __mul__(self,c):
  c=coerce(c);return E(self.a*c.a+2*self.b*c.b,self.a*c.b+self.b*c.a)
 __rmul__=__mul__
 def __truediv__(self,c):
  c=coerce(c);d=c.a*c.a-2*c.b*c.b
  assert d
  return E((self.a*c.a-2*self.b*c.b)/d,(self.b*c.a-self.a*c.b)/d)
def coerce(c):return c if isinstance(c,E) else E(c)
zero=E();one=E(1);T=E(0,1);ii=E(GaussianFraction(K,fmpq_poly(),fmpq_poly([1]),fmpq_poly([1]),False));kk=E(GaussianFraction(K,fmpq_poly([0,1]),fmpq_poly(),fmpq_poly([1]),False))
assert T*T==2 and ii*ii==-1
def encg(c):return {'real':list(map(str,c.real.coeffs())),'imag':list(map(str,c.imag.coeffs())),'den':list(map(str,c.den.coeffs()))}
def enc(c):return [encg(c.a),encg(c.b)]
def encrow(p):return [[list(w),enc(c)] for w,c in sorted(p.items())]
source=json.load(open('work/6207_tau2_univariate_source.json'));families=json.load(open('work/6251_tau2_global_extra_families.json'))['families'];descent=json.load(open('work/6215_double_root_generator_descent.json'))
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i) for i in range(12))+('k',));Cup=[fmpq_mpoly(t,ctx)for t in source['congruence_C_upper']]
def value(p,Z):
 out=z
 for ex,c in p.to_dict().items():
  term=K(c)*GaussianFraction(K,fmpq_poly([0]*int(ex[12])+[1]),fmpq_poly(),fmpq_poly([1]),False)
  for a,e in zip(Z,ex[:12]):
   if e:term*=a**int(e)
  out+=term
 return E(out)
def addto(p,w,c):
 if not c:return
 v=p.get(w,zero)+c
 if v:p[w]=v
 elif w in p:del p[w]
def shifted(p,left,right,c):return {left+w+right:c*v for w,v in p.items() if c*v}
def normal(p,G):
 p=p.copy();out={}
 while p:
  w=max(p);c=p[w];hit=None
  for g in G:
   lead=max(g);n=len(lead)
   for j in range(len(w)-n+1):
    if w[j:j+n]==lead:hit=(g,j,n);break
   if hit:break
  if hit:
   g,j,n=hit
   for v,a in g.items():addto(p,w[:j]+v+w[j+n:],-c*a)
  else:out[w]=c;del p[w]
 return out
def monic(p):
 c=p[max(p)];return {w:a/c for w,a in p.items()}
def compositions(G,bound):
 for a,g in enumerate(G):
  u=max(g)
  for b,h in enumerate(G):
   v=max(h)
   for j in range(len(u)-len(v)+1):
    if u[j:j+len(v)]==v:yield (a,b,'include',j),g,shifted(h,u[:j],u[j+len(v):],one)
   for n in range(1,min(len(u),len(v))):
    if u[-n:]==v[:n] and len(u)+len(v)-n<=bound:yield (a,b,'overlap',n),shifted(g,(),v[n:],one),shifted(h,u[:-n],(),one)
def ncgb(rels):
 G=[]
 for p in rels:
  r=normal(p,G)
  if r:G.append(monic(r))
 processed=set();rounds=0
 while True:
  added=False
  for key,p,q in compositions(G,4):
   if key in processed:continue
   processed.add(key);s=p.copy()
   for w,c in q.items():addto(s,w,-c)
   r=normal(s,G)
   if r:
    assert len(next(iter(r)))<=4
    G.append(monic(r));added=True;print('NEW_GB',len(G),'degree',len(max(r)),'support',len(r),'seconds',time.monotonic()-st,flush=True);break
  if not added:break
  rounds+=1;assert len(G)<150
 checked=0
 for key,p,q in compositions(G,4):
  s=p.copy()
  for w,c in q.items():addto(s,w,-c)
  assert not normal(s,G),('CRITICAL_PAIR_FAILED',key);checked+=1
 assert all(not normal(p,G)for p in rels)
 dims={}
 for d in [2,3,4]:
  leads=[max(g)for g in G if len(max(g))<=d];count=0
  for w in itertools.product(range(4),repeat=d):
   if not any(any(w[j:j+len(v)]==v for j in range(d-len(v)+1))for v in leads):count+=1
  dims[str(d)]=count
 return G,dims,checked
reports=[]
for family in families:
 sign=family['branch_sign'];Z=[GaussianFraction(K,fmpq_poly(list(map(fmpq,v[0]))),fmpq_poly(list(map(fmpq,v[1]))),fmpq_poly([1]),False)for v in family['all_original12_top_coordinates_gaussian_polynomials']]
 q=[]
 for a,b in zip(descent['Cprime_to_normalized_C_diagonal_k_powers'],descent['Cprime_to_normalized_C_diagonal_T_powers']):
  x=E(GaussianFraction(K,fmpq_poly([0]*(-int(a))+[1]),fmpq_poly(),fmpq_poly([1]),False));x=one/x
  q.append(x*T if b else x)
 C=[[zero for _ in range(12)]for _ in range(12)]
 for p,(a,b)in zip(Cup,itertools.combinations(range(12),2)):
  C[a][b]=value(p,Z)*q[a]*q[b]*kk*kk*kk*kk;C[b][a]=-C[a][b]
 assert all(c.a.den.degree()==0 and c.b.den.degree()==0 for row in C for c in row),'POLYNOMIAL_FAMILY_NOT_GLOBAL_ON_K_UNIT'
 for nak in [1,-1]:
  frame=[[zero for _ in range(12)]for _ in range(16)]
  half=E(fmpq(1,2));entries=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-kk)],[(11,half),(14,half)],[(15,one),(2,-half),(8,-half)],[(5,one),(10,one),(0,kk*(kk+2)),(2,(2*kk+1)*half),(8,(2*kk+1)*half),(6,T*half),(9,T*half)]]
  for j,es in enumerate(entries):
   for at,c in es:frame[at][j]=c
  for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=nak*ii;frame[4*b+a][j+6]=-nak*ii
  raw=[[sum((frame[w][j]*C[j][col]for j in range(12)),zero)for w in range(16)]for col in range(6)]
  assert all(c.a.den.degree()==0 and c.b.den.degree()==0 for row in raw for c in row)
  rels=[{divmod(w,4):c for w,c in enumerate(row)if c}for row in raw]
  print('START_GENERIC_GROWTH',sign,nak,'relation_supports',list(map(len,rels)),'seconds',time.monotonic()-st,flush=True)
  G,dims,npairs=ncgb(rels);print('EXACT_GENERIC_GROWTH',sign,nak,dims,'GB',len(G),'pairs',npairs,'seconds',time.monotonic()-st,flush=True)
  assert dims['2']==10 and dims['4']>=37
  reports.append({'branch':sign,'nakayama_sign':nak,'polynomial_original_six_column_relations':[encrow(p)for p in rels],'degree4_truncated_GB':[encrow(p)for p in G],'dimensions':dims,'all_critical_pairs_through_degree4_checked':npairs,'original_relation_remainders_zero':True,'polynomial_relations_define_at_all_closed_k':True,'closed_fibre_H4_lower_bound_by_generic_rank_specialization':dims['4']})
out={'status':'PASS_BOTH_GLOBAL_TAU2_EXTRA_FAMILIES_BOTH_NAKS_ALL_CLOSED_PUNIT_NON_AS_BY_EXACT_GENERIC_GROWTH','field':'QQ(i,sqrt2)(k),i²=-1,T²=2','reports':reports,'scope':'Allκunit on these two explicit polynomial families with original Punit/rank6 have H4>=37 by polynomial matrix minors and exact generic truncated NCGB. Other vertical candidate components at necessity denominator roots remain unclassified; fulltau2/fullAS4OPEN.','seconds':time.monotonic()-st}
Path('work/6253_tau2_extra_generic_growth.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True)
