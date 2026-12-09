"""Exact finite Koszul flags on both A0 normalization charts."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});pd=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));limits=json.loads(Path('work/2471_binary_A0_exact_gauge_limits.json').read_text());K=s.QQ.algebraic_field(s.I,s.sqrt(13),s.sqrt(37));ii=K.from_sympy(s.I);tt=K.from_sympy((s.sqrt(37)+s.sqrt(13))/2);k4theta=K.from_sympy(s.sqrt(13)+s.sqrt(37));PREC=40
assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(13)+s.sqrt(37)))==0
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
def dk(co):return sum((K.convert(s.Rational(c))*k4theta**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
def series_class(E):
 class L:
  def __init__(self,q=0):self.c={k:E(v)for k,v in q.items()if v and k<PREC}if isinstance(q,dict)else({0:E(q)}if q else{})
  def __bool__(self):return bool(self.c)
  def val(self):return min(self.c)if self.c else PREC
  def __neg__(self):return L({k:-v for k,v in self.c.items()})
  def __add__(self,o):
   o=o if isinstance(o,L)else L(o);d=dict(self.c)
   for k,v in o.c.items():d[k]=d.get(k,E.zero)+v
   return L(d)
  __radd__=__add__
  def __sub__(self,o):return self+-(o if isinstance(o,L)else L(o))
  def __rsub__(self,o):return L(o)+-self
  def __mul__(self,o):
   o=o if isinstance(o,L)else L(o);d={}
   for a,v in self.c.items():
    for b,w in o.c.items():
     if a+b<PREC:d[a+b]=d.get(a+b,E.zero)+v*w
   return L(d)
  __rmul__=__mul__
  def __truediv__(self,o):
   o=o if isinstance(o,L)else L(o);assert o;v=o.val();q={k-v:c for k,c in o.c.items()};iv=E.one/q[0];a={0:iv}
   for k in range(1,PREC+abs(v)+2):a[k]=-iv*sum((q.get(j,E.zero)*a.get(k-j,E.zero)for j in range(1,k+1)),E.zero)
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
  def sqrt(self,root):
   v=self.val();assert v%2==0;q={k-v:c for k,c in self.c.items()};assert root*root==q[0];a={0:root};iv=E.one/(2*root)
   for k in range(1,PREC+abs(v)+2):a[k]=(q.get(k,E.zero)-sum((a.get(j,E.zero)*a.get(k-j,E.zero)for j in range(1,k)),E.zero))*iv
   return L({k+v//2:c for k,c in a.items()})
  def constant(self):assert self.val()>=0;return self.c.get(0,E.zero)
 return L


results=[]
for record in limits['cases']:
 chart=record['chart'];S=dk(record['r_square']);R=NativeQuadraticFunctionField(Adapter(),S);rR=R.generator;T0=tt*tt;G=NativeQuadraticFunctionField(R,R(T0-4));deltaG=G.generator
 def liftR(co):return NativeQuadraticFraction(G,co,R.zero)
 rG=liftR(rR)
 def decode(co):return NativeQuadraticFraction(R,dk(co['a']),dk(co['b']))
 Fs={int(j):decode(c)for j,c in record['F'].items()};Gs={int(j):decode(c)for j,c in record['G'].items()};ff=decode(record['f']);Bv={int(j):decode(c)for j,c in record['B'].items()};assert ff.norm()
 def param(co,gaussian=False):return R(sum((K.from_sympy(c)*tt**int(m[0])for m,c in s.Poly(co,ns['t'],domain=s.QQ_I if gaussian else s.QQ).terms()),K.zero))
 N=[[param(c)for c in row]for row in ns['N']];KA=ns['CubicAlgebra'](R,ff);z=KA.generator;zinv=z**2*KA(R.one/ff);v=[KA.zero]*12
 for j,c in Bv.items():v[j]=KA(c)
 for j,c in Fs.items():v[j]=z*KA(c)
 for j,c in Gs.items():v[j]=zinv*KA(c)
 v[11]=z;CC=[[KA.zero]*12 for i in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((KA(c)*v for c,v in zip(row,v)),KA.zero);CC[j][i]=-CC[i][j]
 frame=[[(j,param(co,True))for j,co in enumerate(row)if co]for row in ns['frame'].tolist()];weights=[0,-1,2,1];wd=[]
 for row in range(16):
  for col in range(16):
   ww=sum((KA(a)*CC[i][j]*KA(b)for i,a in frame[row]for j,b in frame[col]),KA.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);ww=ww*(z**exponent if exponent>=0 else zinv**(-exponent));assert not ww.co[1]and not ww.co[2];wd.append(liftR(ww.co[0]))
 print('A0_EXACT_ORIGINAL_CUBIC_W_DESCENT_BUILT',chart,'SECONDS',time.monotonic()-start,flush=True)
 KL=series_class(G);ts=KL({0:G(tt),2:G.one});T=ts*ts;A=T*T-25*T+36;B=T*T-23*T+40;C=(T-1)*(T*T-20*T+28)
 if chart=='D1':
  mu0=tt*(29-17*T0)/1440;mus=KL(G(mu0))
  for it in range(5):mus=mus-(16*A*mus*mus+8*ts*B*mus+C)/(32*A*mus+8*ts*B)
  ds=KL(1);rs=(((T-4)**3/4-4*(T-4)*(T-8)*mus*mus)/B).sqrt(rG)
 else:
  ds=KL()
  for it in range(5):ds=ds-(16*A+8*ts*B*ds+C*ds*ds)/(8*ts*B+2*C*ds)
  mus=1/ds;ells=(((T-4)**3*ds*ds/4-4*(T-4)*(T-8))/B).sqrt(rG);rs=ells/ds
 etas=(4*A*mus+ts*B)/6;deltas=(T-4).sqrt(deltaG);memo={};powers={0:KL(1)}
 def power(e):
  if e not in powers:powers[e]=ts**e
  return powers[e]
 def poly(terms):
  key=tuple((int(e),str(c))for e,c in terms)
  if key not in memo:memo[key]=sum((power(e)*G(K.convert(s.Rational(c)))for e,c in key),KL())
  return memo[key]
 def eb(co):return(poly(co['real'])+poly(co['imag'])*G(ii))/poly(co['den'])
 def e4(co):
  a,b,c,d=map(eb,co);return a+b*etas+(c+d*etas)*rs
 def e8(co):return e4(co[:4])+e4(co[4:])*deltas
 bb=e8(pd['point_quadratic']['b']);cc=e8(pd['point_quadratic']['c']);DD=bb*bb-4*cc;valuation=DD.val();assert valuation<PREC and valuation%2==0;lead=DD.c[valuation];assert lead.norm().norm();Q=NativeQuadraticFunctionField(G,lead);QL=series_class(Q)
 def liftQ(co):return NativeQuadraticFraction(Q,co,G.zero)
 def liftSeries(co):return QL({e:liftQ(c)for e,c in co.c.items()})
 theta=liftSeries(DD).sqrt(Q.generator)
 def e16(co):return liftSeries(e8(co[0]))+theta*liftSeries(e8(co[1]))
 pointseries=[[e16(co)*liftSeries(ds)**w for co,w in zip(row,weights)]for row in pd['points']]
 # Normalize nilpoints by d; the other rows can use any projective unit scaling.
 points=[]
 for j,row in enumerate(pointseries):
  if j<2:row=[co*liftSeries(ds)for co in row]
  else:
   val=min(co.val()for co in row);row=[co*QL({-val:Q.one})for co in row]
  points.append([co.constant()for co in row])
 def limitspace(rows):
  rows=[list(row)for row in rows];cols=[]
  for pivot in range(len(rows)):
   choices=[(rows[i][j].val(),i,j)for i in range(pivot,len(rows))for j in range(4)if j not in cols and rows[i][j]];assert choices
   val,i,j=min(choices);rows[pivot],rows[i]=rows[i],rows[pivot];iv=1/rows[pivot][j];rows[pivot]=[co*iv for co in rows[pivot]]
   for i in range(len(rows)):
    if i!=pivot:
     co=rows[i][j]
     if co:rows[i]=[a-co*b for a,b in zip(rows[i],rows[pivot])]
   cols.append(j)
  return[[co.constant()for co in row]for row in rows]
 subsets={int(j):v for j,v in pd['ideal_point_subsets'].items()};spaces={j:limitspace([pointseries[k]for k in ids])for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in pd['filtration'].items()};wq=list(map(liftQ,wd))
 assert points[:2]==[[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)+deltaG)/2),Q.zero],[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)-deltaG)/2),Q.zero]]
 print('A0_EXACT_CANDIDATE_POINTS_AND_SPACES_BUILT',chart,'AUXVALUATION',valuation,'SECONDS',time.monotonic()-start,flush=True)
 def encR(co):return [[str(a)for a in co.a.to_list()],[str(a)for a in co.b.to_list()]]
 def encG(co):return[encR(co.a),encR(co.b)]
 def encQ(co):return[encG(co.a),encG(co.b)]
 saved={'chart':chart,'aux_leading':encG(lead),'aux_Laurent_valuation':valuation,'points':[[encQ(c)for c in row]for row in points],'spaces':{j:[[encQ(c)for c in row]for row in rows]for j,rows in spaces.items()},'wd':[encG(c)for c in wd]};Path('work/2475_A0_exact_points_'+chart+'.json').write_text(json.dumps(saved,separators=(',',':'))+'\n')
 embedding=None
 for prime in [6977,8537,8753,9257]+list(s.primerange(9300,70000)):
  if prime%8!=1:continue
  roots=[s.sqrt_mod(rad,prime,all_roots=True)for rad in [-1,13,37]]
  if any(not root for root in roots):continue
  im,m13,m37=map(lambda root:int(root[0]),roots);kk=im+m13+m37
  def sampleK(co):
   out=0
   for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  try:
   roots=s.sqrt_mod(sampleK(S),prime,all_roots=True)
   if len(roots)!=2:continue
   rm=int(roots[0])
   def sampleR(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
   roots=s.sqrt_mod(sampleR(G.square),prime,all_roots=True)
   if len(roots)!=2:continue
   dm=int(roots[0])
   def sampleG(co):return(sampleR(co.a)+dm*sampleR(co.b))%prime
   roots=s.sqrt_mod(sampleG(lead),prime,all_roots=True)
   if len(roots)!=2:continue
   tm=int(roots[0])
   for co in wd:sampleG(co)
   for rows in list(spaces.values())+[points]:
    for row in rows:
     for co in row:sampleG(co.a);sampleG(co.b)
  except(ValueError,ZeroDivisionError):continue
  embedding=[int(prime),im,m13,m37,kk,rm,dm,tm];break
 assert embedding
 def sample(co):return(sampleG(co.a)+tm*sampleG(co.b))%prime
 for j,(smaller,letter,target)in list(table.items()):
  base=spaces[smaller];x=next(row for row in spaces[j]if nmod_mat([[sample(c)for c in q]for q in base+[row]],prime).rank()>len(base));table[j]=(smaller,len(points),target);points.append(x)
 def unit(nn):assert nn.norm().norm()
 fil=certify(wq,Q,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn.norm().norm()for nn in norms)
 saved.update(status='PASS',embedding=embedding,points=[[encQ(c)for c in row]for row in points],table=table,filtration=fil,verified_nonzero_norms=197);results.append(saved);Path('work/2475_binary_A0_exact_flags.json.gz').write_bytes(gzip.compress(json.dumps({'status':'PARTIAL'if len(results)<2 else'PASS','scope':'ExactactualA0W andfinite allspaces/allcolonidentities onbothnormalizationcharts. Laurentconstructionnotproofpremise.','cases':results,'seconds':time.monotonic()-start},separators=(',',':')).encode(),9,mtime=0));print('PASS EXACT_A0_FULL_FINITE_KOSZUL_FLAG',chart,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_A0_EXACT_FINITE_KOSZUL_FLAGS',time.monotonic()-start,flush=True)
