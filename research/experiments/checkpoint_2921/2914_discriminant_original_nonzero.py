from pathlib import Path
import json,time,sys,sympy as s,os,subprocess,itertools
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();newctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(11)]+['xi']),ordering='lex');ng=newctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());raw=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']]+[p for ix,p in nn['sources']if ix[:6]==tuple(range(6))]
def transform(p):
 dd={}
 for m,c in p.to_dict().items():
  mon=m[:11]+(m[-2]+2*m[-1],);dd[mon]=dd.get(mon,fmpq(0))+c/fmpq(4)**m[-1]
 return newctx.from_dict(dd)
necessary=[];seen=set()
for p in raw:
 p=transform(p)
 if not p:continue
 ep=int(min(m[-1]for m in p.to_dict()));p=p//ng[-1]**ep;p=p/p.leading_coefficient()
 if str(p)not in seen:seen.add(str(p));necessary.append(p)
P=transform(nn['SS']);vars=['v'+str(j)for j in range(11)]+['xi']
def ser(p):return '+'.join('('+str(c)+')'+''.join('*('+v+'^'+str(e)+')'for v,e in zip(vars,m)if e)for m,c in p.to_dict().items())or'0'
source='ring R=0,(hh,ee,'+','.join(vars)+'),dp;short=0;ideal J='+','.join(ser(p)for p in necessary)+',hh*('+ser(P)+')-1,ee*xi-1;print("DISCRIMINANT_ORIGINAL_INPUT_READY");ideal G=slimgb(J);print(ncols(G));print(dim(G));if(ncols(G)==1 && G[1]==1){print("DISCRIMINANT_ORIGINAL_NONZERO_UNIT_PASS");}int j;for(j=1;j<=ncols(G) && j<=12;j++){print(G[j]);}quit;\n';path=Path('work/2914_discriminant_original_nonzero.sing');path.write_text(source);print('DISCRIMINANT_ORIGINAL_SOURCE_READY',len(necessary),path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());unit=valid and'DISCRIMINANT_ORIGINAL_NONZERO_UNIT_PASS'in rr.stdout.splitlines();out={'status':'PASS_ORIGINAL_NONZERO_DISCRIMINANT_NO_CANDIDATE'if unit else'PROPER_IDEAL_OR_CAS_FAILURE','output':rr.stdout,'stderr':rr.stderr,'necessary_count':len(necessary),'seconds':time.monotonic()-start};print('DISCRIMINANT_ORIGINAL_RESULT',unit,rr.stdout[-3000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_DISCRIMINANT_COVERAGE_RESULT','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print('DISCRIMINANT_ORIGINAL_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2914_discriminant_original_nonzero.json').write_text(json.dumps(out,indent=2)+'\n')
