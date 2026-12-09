from pathlib import Path
import json,time,sys,itertools,os,subprocess
from flint import fmpq_mpoly,fmpq_mpoly_ctx
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='lex');parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());polys=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];mons=[]
for ix in itertools.combinations_with_replacement(range(12),3):
 m=[0]*12
 for j in ix:m[j]+=1
 mons.append(tuple(m))
where={m:k for k,m in enumerate(mons)}
def modser(p):
 dd={}
 for m,c in p.to_dict().items():
  k=where[m[:12]];dd.setdefault(k,[]).append('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else''))
 return '+'.join('('+'+'.join(v)+')*gen('+str(k+1)+')'for k,v in sorted(dd.items()))
source='ring R=0,(xi,eta),dp;short=0;option(redSB);module M='+','.join(modser(p)for p in polys)+';print("POLYNOMIAL_CUBIC_MODULE_INPUT_READY");module G=std(M);print("POLYNOMIAL_CUBIC_MODULE_BASIS_READY");print(ncols(G));int j;int k;for(j=1;j<=ncols(G);j++){for(k=1;k<='+str(len(mons))+';k++){if(G[j][k]!=0){printf("GBEQ %s %s %s",j,k,string(G[j][k]));}}}module V=reduce(G,std(M));if(size(V)==0){print("POLYNOMIAL_CUBIC_MODULE_EXACT_MEMBERSHIP_PASS");}quit;\n';path=Path('work/2916_polynomial_cubic_module_basis.sing');path.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';print('POLYNOMIAL_CUBIC_MODULE_SOURCE_READY',path.stat().st_size,time.monotonic()-start,flush=True)
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());good=valid and'POLYNOMIAL_CUBIC_MODULE_EXACT_MEMBERSHIP_PASS'in rr.stdout.splitlines();out={'status':'PASS_EXACT_QQ_POLYNOMIAL_PARAMETER_MODULE_BASIS'if good else'CAS_FAILURE_OR_NO_BASIS','output':rr.stdout,'stderr':rr.stderr,'compact_monomials':mons,'seconds':time.monotonic()-start};print('POLYNOMIAL_CUBIC_MODULE_RESULT',good,rr.stdout[:1200],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_POLYNOMIAL_PARAMETER_MODULE_BASIS','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print('POLYNOMIAL_CUBIC_MODULE_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2916_polynomial_cubic_module_basis.json').write_text(json.dumps(out,indent=2)+'\n')
