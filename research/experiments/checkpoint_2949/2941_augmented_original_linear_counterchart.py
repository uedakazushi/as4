from pathlib import Path
import json,time,sys,sympy as s,os,subprocess
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();nc=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(11)]+['xi','eta']),ordering='lex');ng=nc.gens();old=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());indices=[r['equation_index']for r in selection['selected']];raw=[fmpq_mpoly(r['divided_equation'],ctx)for r in old['nonzero_chart_equations']]+[p for ix,p in nn['sources']if ix[:6]==tuple(range(6))]+[fmpq_mpoly(parent['nonzero_chart_equations'][i]['divided_equation'],ctx)for i in indices]
def transform(p):
 dd={}
 for m,c in p.to_dict().items():mon=m[:11]+m[-2:];dd[mon]=dd.get(mon,fmpq(0))+c
 return nc.from_dict(dd)
necessary=[];seen=set()
for p in raw:
 p=transform(p)
 if not p:continue
 ep=int(min(m[-1]for m in p.to_dict()));p=p//ng[-1]**ep;p=p/p.leading_coefficient()
 if str(p)not in seen:seen.add(str(p));necessary.append(p)
P=transform(nn['SS']);ep=int(min(m[-1]for m in P.to_dict()));P=P//ng[-1]**ep;P=P/P.leading_coefficient();vars=['v'+str(j)for j in range(11)]+['xi','eta']
def ser(p):return '+'.join('('+str(c)+')'+''.join('*('+v+'^'+str(e)+')'for v,e in zip(vars,m)if e)for m,c in p.to_dict().items())or'0'
source='ring R=0,(zz,hh,ee,'+','.join(vars)+'),dp;short=0;ideal J='+','.join(ser(p)for p in necessary)+',hh*('+ser(P)+')-1,ee*eta-1,zz*(v3-v5)-1;print("AUGMENTED_NORMALIZED_P_LINEAR_INPUT_READY");ideal G=slimgb(J);print("AUGMENTED_NORMALIZED_P_LINEAR_BASIS_READY");print(ncols(G));print(dim(G));if(ncols(G)==1 && G[1]==1){print("AUGMENTED_GLOBAL_ORIGINAL_Z3_EQUALS_Z5_PASS");}int j;for(j=1;j<=ncols(G) && j<=10;j++){print(G[j]);}quit;\n';path=Path('work/2941_augmented_original_linear_counterchart.sing');path.write_text(source);print('AUGMENTED_NORMALIZED_P_SOURCE_READY',len(necessary),ep,path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());unit=valid and'AUGMENTED_GLOBAL_ORIGINAL_Z3_EQUALS_Z5_PASS'in rr.stdout.splitlines();out={'status':'PASS_GLOBAL_ORIGINAL_NONZERO_Z3_EQUALS_Z5'if unit else'PROPER_COUNTERCHART_OR_CAS_FAILURE','output':rr.stdout,'stderr':rr.stderr,'necessary_count':len(necessary),'P_eta_power_removed':ep,'selected_new_quartics':indices,'seconds':time.monotonic()-start};print('AUGMENTED_ORIGINAL_LINEAR_RESULT',unit,rr.stdout[-2500:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_AUGMENTED_LINEAR_NECESSITY_RESULT','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print('AUGMENTED_ORIGINAL_LINEAR_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2941_augmented_original_linear_counterchart.json').write_text(json.dumps(out,indent=2)+'\n')
