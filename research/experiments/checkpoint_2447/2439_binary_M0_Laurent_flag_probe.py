"""GF discovery only: Laurent/Grassmannian limits of finite Koszul flags at M=0."""
import sys,json,gzip,runpy,time,itertools,math
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod,nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});pd=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));p=1009;PREC=20
class L:
 def __init__(self,q=0):self.c={k:int(v)%p for k,v in q.items()if int(v)%p and k<PREC}if isinstance(q,dict)else({0:int(q)%p}if int(q)%p else{})
 def __bool__(self):return bool(self.c)
 def val(self):return min(self.c)if self.c else PREC
 def __neg__(self):return L({k:-v for k,v in self.c.items()})
 def __add__(self,o):
  o=o if isinstance(o,L)else L(o);d=dict(self.c)
  for k,v in o.c.items():d[k]=(d.get(k,0)+v)%p
  return L(d)
 __radd__=__add__
 def __sub__(self,o):return self+-(o if isinstance(o,L)else L(o))
 def __rsub__(self,o):return L(o)+-self
 def __mul__(self,o):
  o=o if isinstance(o,L)else L(o);d={}
  for a,v in self.c.items():
   for b,w in o.c.items():
    if a+b<PREC:d[a+b]=(d.get(a+b,0)+v*w)%p
  return L(d)
 __rmul__=__mul__
 def __truediv__(self,o):
  o=o if isinstance(o,L)else L(o);assert o;v=o.val();q={k-v:c for k,c in o.c.items()};iv=pow(q[0],-1,p);a={0:iv}
  for k in range(1,PREC+abs(v)+4):a[k]=-iv*sum(q.get(j,0)*a.get(k-j,0)for j in range(1,k+1))%p
  return self*L({k-v:c for k,c in a.items()})
 def __rtruediv__(self,o):return L(o)/self
 def __pow__(self,n):
  if n<0:return(1/self)**(-n)
  out=L(1);b=self
  while n:
   if n%2:out=out*b
   n//=2
   if n:b=b*b
  return out
 def sqrt(self,root=None):
  v=self.val();assert v%2==0,('odd valuation',v);q={k-v:c for k,c in self.c.items()};roots=s.sqrt_mod(q[0],p,all_roots=True);assert roots,('nonsquare leading coefficient',q[0]);r=int(roots[0])if root is None else root;assert r*r%p==q[0];a={0:r};iv=pow(2*r,-1,p)
  for k in range(1,PREC+abs(v)+4):a[k]=(q.get(k,0)-sum(a.get(j,0)*a.get(k-j,0)for j in range(1,k)))*iv%p
  return L({k+v//2:c for k,c in a.items()})
 def constant(self):assert self.val()>=0;return self.c.get(0,0)

def limit_space(rows):
 rows=[list(r)for r in rows];pivot=0;cols=[]
 while pivot<len(rows):
  choices=[(rows[i][j].val(),i,j)for i in range(pivot,len(rows))for j in range(4)if j not in cols and rows[i][j]]
  if not choices:break
  val,i,j=min(choices);rows[pivot],rows[i]=rows[i],rows[pivot];iv=1/rows[pivot][j];rows[pivot]=[co*iv for co in rows[pivot]]
  for i in range(len(rows)):
   if i!=pivot:
    co=rows[i][j]
    if co:rows[i]=[a-co*b for a,b in zip(rows[i],rows[pivot])]
  cols.append(j);pivot+=1
 assert pivot==len(rows)
 result=[[co.constant()for co in row]for row in rows];assert nmod_mat(result,p).rank()==len(rows);return result
results=[]
for ep,rp in [(393,64),(393,945),(616,50),(616,959)]:
 tp=396;im=469;ts=L({0:tp,2:1});T=ts*ts;A=T*T-25*T+36;B=T*T-23*T+40;eta=((T-4)*(4*T-7)).sqrt(ep);mu=(-ts*B+6*eta)/(4*A);rr=((T-4)*(T*T-8*T+10+4*ts*(T-8)*mu)/(2*A)).sqrt(rp);delta=(T-4).sqrt();memo={}
 def poly(terms):
  key=tuple((int(e),str(c))for e,c in terms)
  if key not in memo:
   out=L()
   for e,c in key:
    co=s.Rational(c);out+=ts**e*(int(co.p)*pow(int(co.q),-1,p)%p)
   memo[key]=out
  return memo[key]
 def eb(co):return(poly(co['real'])+im*poly(co['imag']))/poly(co['den'])
 def e4(co):
  a,b,c,d=map(eb,co);return a+eta*b+rr*(c+eta*d)
 def e8(co):return e4(co[:4])+delta*e4(co[4:])
 bb=e8(pd['point_quadratic']['b']);cc=e8(pd['point_quadratic']['c']);D=bb*bb-4*cc
 try:theta=D.sqrt()
 except AssertionError as exc:print('GF_SKIP_AUX_NOT_SPLIT',ep,rp,str(exc),flush=True);continue
 def e16(co):return e8(co[0])+theta*e8(co[1])
 points=[[e16(co)for co in row]for row in pd['points']];subsets={int(j):v for j,v in pd['ideal_point_subsets'].items()};spaces={j:limit_space([points[k]for k in ids])for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in pd['filtration'].items()}
 limpoints=[]
 for row in points:
  v=min(co.val()for co in row);limpoints.append([(co*L({-v:1})).constant()for co in row])
 for j,(smaller,letter,target)in list(table.items()):
  base=spaces[smaller];rank=len(base);x=next(row for row in spaces[j]if nmod_mat(base+[row],p).rank()>rank);table[j]=(smaller,len(limpoints),target);limpoints.append(x)
 def mapB(co):
  def raw(q):return[(int(m[0]),str(c))for m,c in q.to_dict().items()]
  return eb({'real':raw(co.real),'imag':raw(co.imag),'den':raw(co.den)})
 def mapH(co):return mapB(co.a)+eta*mapB(co.b)
 def mapF(co):return mapH(co.a)+rr*mapH(co.b)
 wd=[mapF(co).constant()for co in ns['descended']]
 class Adapter:
  zero=nmod(0,p);one=nmod(1,p)
  def __call__(self,v):return nmod(v,p)
 F=NativeQuadraticFunctionField(Adapter(),nmod(1,p));sample=lambda co:int(co.a)
 print('GF_M0_FLAT_SPACES',ep,rp,'pointvals',[[co.val()for co in row]for row in points],'pointlimits',limpoints[:6],flush=True)
 try:
  fil=certify([F(co)for co in wd],F,sample,p,{j:[[F(c)for c in row]for row in rows]for j,rows in spaces.items()},[[F(c)for c in row]for row in limpoints],table,int(pd['full']),unit_callback=lambda nn:None);norms=fil.pop('pivot_norms');result={'status':'PASS_GF_ONLY','eta':ep,'r':rp,'t':tp,'p':p,'spaces':spaces,'points':limpoints,'table':table,'filtration':fil,'norms':len(norms)}
 except (AssertionError,StopIteration,ZeroDivisionError)as exc:result={'status':'FAIL_GF_ONLY','eta':ep,'r':rp,'error':str(exc),'spaces':spaces,'points':limpoints,'table':table};print('GF_M0_LIMIT_FLAG_FAILURE',str(exc),flush=True)
 results.append(result);Path('work/2439_binary_M0_Laurent_flag_probe.json').write_text(json.dumps({'scope':'GF discovery only, truncated Laurent/Grassmannian limits at M0; no char0claim','results':results,'seconds':time.monotonic()-start},indent=2)+'\n');print('GF_M0_LIMIT_FLAG_RESULT',result['status'],ep,rp,'SECONDS',time.monotonic()-start,flush=True)
