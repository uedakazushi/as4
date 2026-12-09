from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row[:11]]for row in data['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();P=nn['SS'];L=[g[0]+g[-2]*g[8]-g[-2]*g[10],g[1]-g[8]-2*g[9]+2*g[10],g[2]-g[8]-g[9]+g[10],g[3]+g[8]+g[9]-g[10],2*g[4]-g[8],g[5]-(g[-2]-1)*(g[8]+g[9])-g[10],g[6]-g[8]-g[9]-(g[-2]-1)*g[10],g[7]-g[8]-2*g[9]];print('NATIVE_GENERIC_495_PFAFFIANS_READY',time.monotonic()-start,flush=True)
prime=1009;xx,ee=2,3;px=[pow(xx,j,prime)for j in range(20)];pe=[pow(ee,j,prime)for j in range(20)];mons=[]
for ix in itertools.combinations_with_replacement(range(11),5):
 m=[0]*11
 for j in ix:m[j]+=1
 mons.append(tuple(m))
col={m:j for j,m in enumerate(mons)}
def ev(poly):
 out={}
 for m,c in poly.to_dict().items():
  k=m[:11];co=int(c.numerator)*pow(int(c.denominator),-1,prime)*px[m[-2]]*pe[m[-1]]%prime;out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
base=[(ix,ev(p))for ix,p in nn['sources']];rows=[]
for ix,d in base:
 for k in range(11):
  r=[0]*len(mons)
  for m,co in d.items():
   mm=list(m);mm[k]+=1;r[col[tuple(mm)]]=co
  rows.append(r)
print('NUMERIC_EVALUATE_BASE_FIRST_MATRIX_READY',len(rows),len(mons),time.monotonic()-start,flush=True);matrix=nmod_mat(rows,prime);rr,rk=matrix.transpose().rref();indices=[];j=0
for i in range(rk):
 while not rr[i,j]:j+=1
 indices.append(j);j+=1
Path('work/2854_independent_source_indices.json').write_text(json.dumps({'prime':prime,'point':[xx,ee],'rank':rk,'source_indices':indices},indent=2)+'\n');print('NUMERIC_INDEPENDENT_ORIGINAL_SOURCES',rk,time.monotonic()-start,flush=True)
del rows,matrix,rr
import subprocess,os,gzip
inverse={}
def residue(c):
 d=int(c.denominator)
 if d not in inverse:inverse[d]=pow(d,-1,prime)
 co=int(c.numerator)*inverse[d]%prime
 return co if co<=prime//2 else co-prime

def group(poly):
 out={}
 for m,c in poly.to_dict().items():
  cc=residue(c)
  if cc:out.setdefault(m[:11],{})[m[-2:]]=cc
 return out

def polynomial(d):
 terms=[]
 for (a,b),co in sorted(d.items()):
  factors=[str(co)]
  if a:factors.append('xi'if a==1 else'(xi^'+str(a)+')')
  if b:factors.append('eta'if b==1 else'(eta^'+str(b)+')')
  terms.append('*'.join(factors))
 return '+'.join(terms).replace('+-','-')or'0'
cache={};path=Path('work/2854_functionfield_degree5_module.sing')
with path.open('w')as f:
 f.write('ring R=(1009,xi,eta),(t),dp;short=0;module M;\n')
 for number,index in enumerate(indices,1):
  pf_index,k=divmod(index,11)
  if pf_index not in cache:cache[pf_index]=[(m,polynomial(d))for m,d in group(nn['sources'][pf_index][1]).items()]
  terms=[]
  for m,co in cache[pf_index]:
   mm=list(m);mm[k]+=1;terms.append('('+co+')*gen('+str(col[tuple(mm)]+1)+')')
  f.write('M['+str(number)+']='+'+'.join(terms)+';\n')
 f.write('print("FIXED_DEGREE_MODULE_INPUT_READY");module G=std(M);print("FIXED_DEGREE_MODULE_BASIS_READY");print(ncols(G));vector V;int allzero=1;\n')
 for k,l in enumerate(L):
  target=P*g[10]*l;terms=['('+polynomial(d)+')*gen('+str(col[m]+1)+')'for m,d in group(target).items()];f.write('V=reduce('+'+'.join(terms)+',G);print("TARGET_'+str(k)+'");if(V!=0){allzero=0;print("NONZERO");print(size(V));}else{print("ZERO");}\n')
 f.write('if(allzero==1){print("GF_FUNCTIONFIELD_ALL8_DEGREE5_MEMBERSHIP_PASS");}quit;\n')
print('FIXED_DEGREE_MODULE_SOURCE_WRITTEN',path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);out={'status':'FIXED_DEGREE_FUNCTIONFIELD_MODULE_EXPERIMENT','returncode':rr.returncode,'stdout':rr.stdout,'stderr':rr.stderr,'seconds':time.monotonic()-start};print('FIXED_DEGREE_MODULE_RESULT',rr.returncode,rr.stdout[-3000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:
 out={'status':'TIMEOUT_NO_FUNCTIONFIELD_MEMBERSHIP_RESULT','timeout_seconds':120,'partial_stdout':str(exc.stdout),'seconds':time.monotonic()-start};print('FIXED_DEGREE_MODULE_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2854_functionfield_degree5_module.json').write_text(json.dumps(out,indent=2)+'\n')
