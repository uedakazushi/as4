from pathlib import Path
import json,time,sympy as s,sys,itertools,subprocess,os
from functools import lru_cache
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);V=list(s.symbols('v0:11'));vars=[V[k]for k in[0,2,4,5,8,10]]+[xi,eta];j=json.loads(Path('work/2865_reduced_L7_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in j['canonical_kernel']]);sub={V[7]:1,V[9]:-xi/2,V[1]:(3-xi)/2,V[3]:(2*V[4]+2*V[8]+xi-3)/4,V[6]:(-4*V[10]*xi-2*V[4]-2*V[8]+4*V[10]+xi-4*eta+3)/4};vv=s.Matrix([co.subs(sub)for co in V]);ctx=fmpq_mpoly_ctx.get(tuple(map(str,vars)),ordering='lex');C=[[ctx.constant(0)for k in range(12)]for i in range(12)]
for co,(i,k)in zip(N*vv,PAIRS):
 pp=s.Poly(s.cancel(eta*co),*vars,domain=s.QQ);v=ctx.from_dict({m:fmpq(str(c))for m,c in pp.terms()});C[i][k]=v;C[k][i]=-v
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if k%2==0 else 1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),ctx.constant(0))
P=pf(tuple(range(6)));sources=[];seen=set();parameter_only=[];constant=[];ee=ctx.gens()[-1]
for ix in itertools.combinations(range(12),8):
 poly=pf(ix)
 if not poly:continue
 power=int(min(m[-1]for m in poly.to_dict()));poly=poly//ee**power;poly=poly/poly.leading_coefficient();key=str(poly)
 if key in seen:continue
 seen.add(key);sources.append((ix,power,poly))
 if all(not any(m[:6])for m in poly.to_dict()):parameter_only.append(key)
 if poly.is_constant():constant.append(key)
print('L7_LINEAR_SUBSTITUTED_ORIGINAL_PFS',len(sources),'PARAMETER_ONLY',parameter_only,'CONSTANT',constant,time.monotonic()-start,flush=True)
def ser(poly):
 terms=[]
 for mon,c in poly.to_dict().items():
  factors=['('+str(c)+')']+[('('+str(v)+'^'+str(e)+')')for v,e in zip(vars,mon)if e];terms.append('*'.join(factors))
 return '+'.join(terms)or'0'
source='ring R=0,(h,t,'+','.join(map(str,vars))+'),dp;short=0;option(redSB);ideal J='+','.join(ser(p)for ix,e,p in sources)+',h*('+ser(P)+')-1,t*eta-1;ideal G=slimgb(J);print("EXACT_L7_LINEAR_REDUCED_CAS_READY");print(ncols(G));if(ncols(G)==1 && G[1]==1){print("EXACT_GLOBAL_L7_NECESSITY_UNIT");}print(G);quit;\n';path=Path('work/2873_L7_chart_linear_reduction.sing');path.write_text(source);print('REDUCED_GLOBAL_QQ_SOURCE_READY',path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);good=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'EXACT_GLOBAL_L7_NECESSITY_UNIT'in rr.stdout.splitlines();out={'status':'PASS_GLOBAL_L7_NECESSITY_AFTER_PROVED_LINEAR_REDUCTION'if good else'NOT_UNIT_OR_CAS_FAILURE','source':source,'output':rr.stdout,'stderr':rr.stderr,'linear_substitutions':{str(v):str(c)for v,c in sub.items()},'normalized_P':str(P),'parameter_only_Pfs':parameter_only,'constant_Pfs':constant,'seconds':time.monotonic()-start};print('L7_REDUCED_GLOBAL_RESULT',rr.returncode,rr.stdout[-3000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:out={'status':'TIMEOUT_NO_GLOBAL_L7_RESULT','partial_stdout':str(exc.stdout),'source':source,'seconds':time.monotonic()-start};print('L7_REDUCED_GLOBAL_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2873_L7_chart_linear_reduction.json').write_text(json.dumps(out,indent=2)+'\n')
