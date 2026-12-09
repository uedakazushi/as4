from pathlib import Path
import json,time,sys,itertools,sympy as s,os,subprocess
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];sources=[p for ix,p in nn['sources']]+[p*g[j]for p in cubics for j in range(12)];mons=[]
for ix in itertools.combinations_with_replacement(range(12),4):
 m=[0]*12
 for j in ix:m[j]+=1
 mons.append(tuple(m))
where={m:k for k,m in enumerate(mons)}
def ser(p):
 dd={}
 for m,c in p.to_dict().items():
  k=where[m[:12]];dd.setdefault(k,[]).append('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else''))
 return '+'.join('('+'+'.join(v)+')*gen('+str(k+1)+')'for k,v in sorted(dd.items()))or'0'
primitive=[];seen=set()
for p in sources:
 ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;p=p/p.leading_coefficient()
 if str(p)not in seen:seen.add(str(p));primitive.append(p)
target=nn['SS']*(g[4]-g[1]+(g[-2]-1)*g[9]-(g[-1]+g[-2])*g[11]);ep=int(min(m[-1]for m in target.to_dict()));target=target//g[-1]**ep
source='ring R=0,(xi,eta),dp;short=0;module M='+','.join(ser(p)for p in primitive)+';vector T='+ser(target)+';print("POLYNOMIAL_QUARTIC_MODULE_INPUT_READY");module G=std(M);print("POLYNOMIAL_QUARTIC_MODULE_BASIS_READY");print(ncols(G));vector V=reduce(T,G);if(V==0){print("GLOBAL_QQ_POLYNOMIAL_PL_NECESSITY_PASS");}else{print("POLYNOMIAL_PL_TARGET_NOT_IN_MODULE");print(size(V));}quit;\n';path=Path('work/2923_polynomial_quartic_module_linear.sing');path.write_text(source);print('POLYNOMIAL_QUARTIC_MODULE_SOURCE_READY',len(primitive),path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());good=valid and'GLOBAL_QQ_POLYNOMIAL_PL_NECESSITY_PASS'in rr.stdout.splitlines();out={'status':'PASS_GLOBAL_QQ_POLYNOMIAL_PL_NECESSITY'if good else'NONMEMBER_OR_CAS_FAILURE','output':rr.stdout,'stderr':rr.stderr,'source_count':len(primitive),'seconds':time.monotonic()-start};print('POLYNOMIAL_QUARTIC_MODULE_RESULT',good,rr.stdout[-1200:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_POLYNOMIAL_QUARTIC_MODULE_NECESSITY','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print('POLYNOMIAL_QUARTIC_MODULE_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2923_polynomial_quartic_module_linear.json').write_text(json.dumps(out,indent=2)+'\n')
