from pathlib import Path
import json,time,sys,sympy as s,itertools,os,subprocess
from flint import nmod_mat,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];sources=[p for ix,p in nn['sources']]+[p*g[j]for p in cubics for j in range(12)];target=nn['SS']*(g[4]-g[1]+(g[-2]-1)*g[9]-(g[-1]+g[-2])*g[11]);mons=[]
for ix in itertools.combinations_with_replacement(range(12),4):
 m=[0]*12
 for j in ix:m[j]+=1
 mons.append(tuple(m))
where={m:k for k,m in enumerate(mons)};prime=1009;xx,ee=3,5;A=nmod_mat(len(mons),len(sources),prime)
for j,p in enumerate(sources):
 for m,c in p.to_dict().items():A[where[m[:12]],j]=(int(A[where[m[:12]],j])+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,m[-2],prime)*pow(ee,m[-1],prime))%prime
RR,rank=A.rref();piv=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 piv.append(j);j+=1
print('GENERIC_MODULE_POINT_ROW_BASIS',rank,time.monotonic()-start,flush=True)
def module_ser(p):
 grouped={}
 for m,c in p.to_dict().items():
  k=where[m[:12]];grouped.setdefault(k,[]).append('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else''))
 return '+'.join('('+ '+'.join(parts)+')*gen('+str(k+1)+')'for k,parts in sorted(grouped.items()))or'0'
source='ring R=(0,xi,eta),(z),dp;short=0;module M='+','.join(module_ser(sources[j])for j in piv)+';vector T='+module_ser(target)+';print("GENERIC_LINEAR_MODULE_INPUT_READY");module G=std(M);print("GENERIC_LINEAR_MODULE_BASIS_READY");vector V=reduce(T,G);if(V==0){print("EXACT_QQ_FIELD_P_LINEAR_NECESSITY_PASS");}else{print("GENERIC_LINEAR_TARGET_NONZERO");print(size(V));}quit;\n';path=Path('work/2912_generic_module_linear_necessity.sing');path.write_text(source);print('GENERIC_LINEAR_MODULE_SOURCE_READY',path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());good=valid and'EXACT_QQ_FIELD_P_LINEAR_NECESSITY_PASS'in rr.stdout.splitlines();out={'status':'PASS_GENERIC_QQ_FUNCTION_FIELD_LINEAR_NECESSITY_ONLY'if good else'NONMEMBER_OR_CAS_FAILURE','output':rr.stdout,'stderr':rr.stderr,'selected_source_indices':piv,'point_basis_rank':rank,'seconds':time.monotonic()-start};print('GENERIC_LINEAR_MODULE_RESULT',good,rr.stdout[-2000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_GENERIC_LINEAR_NECESSITY_RESULT','partial_stdout':str(e.stdout),'selected_source_indices':piv,'seconds':time.monotonic()-start};print('GENERIC_LINEAR_MODULE_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2912_generic_module_linear_necessity.json').write_text(json.dumps(out,indent=2)+'\n')
