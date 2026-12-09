from pathlib import Path
import json,time,sys,sympy as s
from flint import fmpq,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();raw=[p for ix,p in nn['sources']];zero=[];norm=[]
for p in raw:
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});ep=int(min(m[-1]for m in z.to_dict()));z=z//g[-1]**ep;lc=z.leading_coefficient();zero.append(z/lc);norm.append((ep,lc))
K=max(a for a,b in norm);full=[p*g[-1]**(K-ep)/lc for p,(ep,lc)in zip(raw,norm)]
class Laurent:
 __slots__=('p','x','e','cache')
 def __init__(self,p,x=0,e=0):
  self.cache=None
  if not p:self.p=p;self.x=0;self.e=0;return
  content=p.term_content().monoms()[0];a=int(content[-2]);b=int(content[-1]);self.p=p if not(a or b)else p//(g[-2]**a*g[-1]**b);self.x=int(x+a);self.e=int(e+b)
 def __bool__(self):return bool(self.p)
 def __neg__(self):return Laurent(-self.p,self.x,self.e)
 def __add__(self,other):
  if not self:return other
  if not other:return self
  a=min(self.x,other.x);b=min(self.e,other.e);p=self.p*g[-2]**(self.x-a)*g[-1]**(self.e-b)+other.p*g[-2]**(other.x-a)*g[-1]**(other.e-b);return Laurent(p,a,b)
 def __sub__(self,other):return self+-other
 def __mul__(self,other):return Laurent(self.p*other.p,self.x+other.x,self.e+other.e)
 def groups(self):
  if self.cache is None:
   dd={}
   for m,c in self.p.to_dict().items():dd.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
   self.cache={m:Laurent(ctx.from_dict(co),self.x,self.e)for m,co in dd.items()}
  return self.cache
 def coefficient(self,m):
  if self.cache is not None:return self.cache.get(m,zerolp)
  if not self.p:return zerolp
  low=0;high=len(self.p)
  while low<high:
   middle=(low+high)//2;prefix=self.p.monomial(middle)[:12]
   if prefix>m:low=middle+1
   else:high=middle
  dd={}
  while low<len(self.p):
   monomial=self.p.monomial(low)
   if monomial[:12]!=m:break
   dd[(0,)*12+monomial[-2:]]=self.p.coefficient(low);low+=1
  return Laurent(ctx.from_dict(dd),self.x,self.e)if dd else zerolp
 def unit(self):return bool(self.p)and len(self.p)==1 and next(iter(self.p.to_dict()))==(0,)*14
 def inverse_unit(self):
  assert self.unit();return Laurent(ctx.constant(1/self.p.leading_coefficient()),-self.x,-self.e)
 def encode(self):return {'polynomial':str(self.p),'xi_shift':self.x,'eta_shift':self.e}
zerolp=Laurent(ctx.constant(0));one=Laurent(ctx.constant(1))
import gzip,os,subprocess
with gzip.open('work/2958_cubic_cache.json.gz','rt')as stream:cache=json.load(stream)
def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])
basis=[decode(v)for v in cache['basis']];pivots=[tuple(m)for m in cache['summary']['pivots']];parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());rows=[]
for i in cache['summary']['pending_sources']:
 r=Laurent(fmpq_mpoly(parent['nonzero_chart_equations'][i]['divided_equation'],ctx));red=[]
 for j,pivot in enumerate(pivots):
  c=r.coefficient(pivot)
  if c:r=r-c*basis[j];red.append([j,c.encode()])
 assert r;rows.append({'source':i,'row':r,'reductions':red})
columns=set(m for rec in rows for m in rec['row'].groups());columns=sorted(columns,key=lambda m:(-sum(bool(rec['row'].coefficient(m))for rec in rows),sum(len(rec['row'].coefficient(m).p)for rec in rows)));env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';attempts=[];pc3=__import__('flint').fmpq_mpoly_ctx.get(('xi','eta','z'),ordering='lex')
def ser(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
for col in columns:
 coeffs=[];seen=set();gg=None
 for k,rec in enumerate(rows):
  c=rec['row'].coefficient(col)
  if not c:continue
  lc=c.p.leading_coefficient();p=c.p/lc
  if str(p)in seen:continue
  seen.add(str(p));coeffs.append((k,c,lc,p));gg=p if gg is None else gg.gcd(p)
 if gg is None or gg.total_degree()>0:continue
 index=len(attempts);path=Path('work/2959_bezout_cubic_column_'+str(index)+'.sing');source='ring R=0,(xi,eta,z),dp;short=0;ideal J='+','.join(ser(rec[3])for rec in coeffs)+',z*xi*eta-1;ideal G=std(J);if(ncols(G)==1 && G[1]==1){ideal H=1;matrix U=lift(J,H);poly check=0;int j;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=1){ERROR("Invalid Bezout lift");}print("CUBIC_COLUMN_BEZOUT_UNIT_PASS");for(j=1;j<ncols(J);j++){printf("BEZ_COEF %s %s",j,string(U[j,1]));}}else{print("CUBIC_COLUMN_PROPER_IDEAL");print(G);}quit;\n';path.write_text(source)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=10)
 except subprocess.TimeoutExpired:attempts.append({'column':list(map(int,col)),'status':'TIMEOUT'});continue
 valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());unit=valid and'CUBIC_COLUMN_BEZOUT_UNIT_PASS'in rr.stdout.splitlines();attempts.append({'column':list(map(int,col)),'status':'UNIT'if unit else'PROPER_OR_ERROR','output':rr.stdout,'stderr':rr.stderr});print('CUBIC_BEZOUT_COLUMN_RESULT',index,len(coeffs),unit,time.monotonic()-start,flush=True)
 if unit:
  qlist={}
  for line in rr.stdout.splitlines():
   if not line.startswith('BEZ_COEF '):continue
   _,h,p=line.split(' ',2);u=zerolp
   for m,c in fmpq_mpoly(p,pc3).to_dict().items():u=u+Laurent(ctx.constant(c),int(m[0]-m[2]),int(m[1]-m[2]))
   k,c,lc,pol=coeffs[int(h)-1];qlist[k]=u*Laurent(ctx.constant(1/lc),-c.x,-c.e)
  combo=zerolp;check=zerolp;witness=[]
  for k,q in qlist.items():combo=combo+q*rows[k]['row'];check=check+q*rows[k]['row'].coefficient(col);witness.append({'pending_row_source':rows[k]['source'],'pending_reductions':rows[k]['reductions'],'coefficient':q.encode()})
  assert not(check-one);assert not(combo.coefficient(col)-one);out={'status':'PASS_EXACT_QQ_LAURENT_BEZOUT_CUBIC_UNIT_PIVOT','column':list(map(int,col)),'new_cubic_row':combo.encode(),'necessary_row_witness':witness,'attempts':attempts,'seconds':time.monotonic()-start};Path('work/2959_bezout_cubic_pivot.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_BEZOUT_CUBIC_UNIT_PIVOT_PASS',len(combo.p),time.monotonic()-start,flush=True);break
 if len(attempts)>=10:break
else:pass
if not Path('work/2959_bezout_cubic_pivot.json').exists():Path('work/2959_bezout_cubic_pivot.json').write_text(json.dumps({'status':'NO_BEZOUT_UNIT_COLUMN_IN_BOUNDED_SEARCH','attempts':attempts,'seconds':time.monotonic()-start},indent=2)+'\n')
