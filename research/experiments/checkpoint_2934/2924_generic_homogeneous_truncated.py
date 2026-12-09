from pathlib import Path
import json,time,sys,itertools,sympy as s,os,subprocess
from flint import fmpq,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta,t,rho=s.symbols('xi eta t rho',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];sources=[p for ix,p in nn['sources']]+cubics;primitive=[];seen=set()
for p in sources:
 ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;p=p/p.leading_coefficient()
 if str(p)not in seen:seen.add(str(p));primitive.append(p)
def ser(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],[]).append('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else''))
 return '+'.join('('+'+'.join(v)+')'+''.join('*(v'+str(j)+'^'+str(e)+')'for j,e in enumerate(m)if e)for m,v in sorted(dd.items()))or'0'
model=json.loads(Path('work/2887_reduced_B_model.json').read_text());targets=[];labels=[]
for j in range(12):
 if j in[0,9,11]:continue
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));a=s.diff(expr,t);b=expr.subs(t,0)
 def param(p):return ctx.from_dict({(0,)*12+m:fmpq(str(c))for m,c in s.Poly(p,xi,eta,domain=s.QQ).terms()})
 L=g[j]-param(a)*g[9]-param(b)*g[11];targets.append(nn['SS']*g[11]*L);labels.append(j)
source='ring R=(0,xi,eta),('+','.join('v'+str(j)for j in range(12))+'),dp;short=0;int degBound=5;ideal J='+','.join(ser(p)for p in primitive)+';print("GENERIC_HOMOGENEOUS_DEG5_INPUT_READY");ideal G=std(J);print("GENERIC_HOMOGENEOUS_DEG5_BASIS_READY");print(ncols(G));ideal T='+','.join(ser(p)for p in targets)+';ideal V=reduce(T,G);int j;int good=1;for(j=1;j<=ncols(V);j++){if(V[j]!=0){good=0;print("NONZERO_TRUNCATED_TARGET");print(j);print(size(V[j]));}}if(good==1){print("GENERIC_EXACT_QQ_DEG5_ALL_NINE_LINEAR_NECESSITIES_PASS");}quit;\n';path=Path('work/2924_generic_homogeneous_truncated.sing');path.write_text(source);print('GENERIC_HOMOGENEOUS_TRUNCATED_SOURCE_READY',len(primitive),path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());good=valid and'GENERIC_EXACT_QQ_DEG5_ALL_NINE_LINEAR_NECESSITIES_PASS'in rr.stdout.splitlines();out={'status':'PASS_GENERIC_QQ_FIELD_ALL_NINE_LINEAR_NECESSITIES'if good else'NONZERO_TARGET_OR_CAS_FAILURE','output':rr.stdout,'stderr':rr.stderr,'target_defect_labels':labels,'source_count':len(primitive),'degree_bound':5,'seconds':time.monotonic()-start};print('GENERIC_TRUNCATED_RESULT',good,rr.stdout[-2000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_GENERIC_TRUNCATED_NECESSITY_RESULT','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print('GENERIC_TRUNCATED_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2924_generic_homogeneous_truncated.json').write_text(json.dumps(out,indent=2)+'\n')
