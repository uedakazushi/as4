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
import os,subprocess
from flint import fmpq_mpoly_ctx
fac=json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text());C=Laurent(fmpq_mpoly(fac['primitive_row']['polynomial'],ctx),fac['primitive_row']['xi_shift'],fac['primitive_row']['eta_shift'])
def decode(v):return Laurent(fmpq_mpoly(v['polynomial'],ctx),v['xi_shift'],v['eta_shift'])
coefficient_items=list(C.groups().items());factors=[c for m,c in coefficient_items];pc3=fmpq_mpoly_ctx.get(('xi','eta','z'),ordering='lex')
def ser(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
source='ring R=0,(xi,eta,z),dp;short=0;option(redSB);ideal J='+','.join(ser(q.p)for q in factors)+',z*xi*eta-1;ideal G=std(J);matrix U=lift(J,G);int i;int j;poly check;for(j=1;j<=ncols(G);j++){check=0;for(i=1;i<=ncols(J);i++){check=check+J[i]*U[i,j];}if(check!=G[j]){ERROR("Incorrect coefficient ideal lift");}printf("IDEAL_GEN %s %s",j,string(G[j]));for(i=1;i<ncols(J);i++){if(U[i,j]!=0){printf("IDEAL_COEF %s %s %s",j,i,string(U[i,j]));}}}ideal B=reduce(J,G);if(size(B)!=0){ERROR("Original coefficient ideal not covered");}print("EXACT_CUBIC_COEFFICIENT_IDEAL_COMPRESSION_PASS");quit;\n';path=Path('work/2965_primitive_cubic_coefficient_ideal.sing');path.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=10);assert rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'EXACT_CUBIC_COEFFICIENT_IDEAL_COMPRESSION_PASS'in rr.stdout.splitlines(),(rr.stdout,rr.stderr)
def image(expr):
 result=zerolp
 for m,c in fmpq_mpoly(expr,pc3).to_dict().items():result=result+Laurent(ctx.constant(c),int(m[0]-m[2]),int(m[1]-m[2]))
 return result
gens={};witness={}
for line in rr.stdout.splitlines():
 if line.startswith('IDEAL_GEN '):_,j,p=line.split(' ',2);gens[int(j)]=image(p)
 if line.startswith('IDEAL_COEF '):_,j,i,p=line.split(' ',3);i=int(i)-1;witness.setdefault(int(j),[]).append([i,image(p)*Laurent(ctx.constant(1),-factors[i].x,-factors[i].e)])
out=[]
for j,gen in gens.items():
 answer=zerolp
 for i,q in witness.get(j,[]):answer=answer+q*factors[i]
 assert not(answer-gen)
 if not gen:continue
 row=gen*C;out.append({'coefficient_ideal_generator':gen.encode(),'necessary_cubic_row':row.encode(),'factor_witness':[[i,q.encode()]for i,q in witness.get(j,[])]});print('COMPRESSED_NECESSARY_CUBIC_COEFFICIENT_GENERATOR',j,gen.encode(),len(row.p),flush=True)
Path('work/2965_primitive_cubic_coefficient_ideal.json').write_text(json.dumps({'status':'PASS_EXACT_PRIMITIVE_CUBIC_COEFFICIENT_IDEAL','compact_coefficient_monomials':[[int(v)for v in m]for m,c in coefficient_items],'compressed_additional_rows':out,'source':source,'output':rr.stdout,'scope':'All xi*eta nonzero, originalu11nonzero candidates; no additionalbasefactor inverted.','seconds':time.monotonic()-start},indent=2)+'\n');print('EXACT_COEFFICIENT_IDEAL_CUBIC_COMPRESSION_PASS',len(out),time.monotonic()-start,flush=True)
