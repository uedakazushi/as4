from pathlib import Path
import json,time,sys,itertools,sympy as s,subprocess,os
from functools import lru_cache
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();xi,eta,t=s.symbols('xi eta t',real=True);U=list(s.symbols('u0:11'));vars=U+[xi,eta];d=json.loads(Path('work/2890_adapted_nonzero_candidate_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);values=s.Matrix(U+[s.Integer(1)]);ctx=fmpq_mpoly_ctx.get(tuple(map(str,vars)),ordering='lex');C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*values,PAIRS):
 pp=s.Poly(s.cancel(eta*co),*vars,domain=s.QQ);co=ctx.from_dict({m:fmpq(str(c))for m,c in pp.terms()});C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
P=pf(tuple(range(6)));generators=[];seen=set();ee=ctx.gens()[-1]
for ix in itertools.combinations(range(12),8):
 poly=pf(ix)
 if not poly:continue
 power=int(min(m[-1]for m in poly.to_dict()));poly=poly//ee**power;poly=poly/poly.leading_coefficient();key=str(poly)
 if key in seen:continue
 seen.add(key);generators.append(poly)
def ser_native(poly):return '+'.join('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(vars,m)if e)for m,c in poly.to_dict().items())or'0'
def ser_sym(poly):return '+'.join('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(vars,m)if e)for m,c in s.Poly(poly,*vars,domain=s.QQ).terms())or'0'
defects=[U[j]for j in d['defect_indices']];quad=U[9]**2+xi*U[9]+eta;f0=s.sympify(d['candidate_remaining_U0'],locals={'xi':xi,'eta':eta,'t':t}).subs(t,U[9]);relation=s.cancel(U[0]-f0).as_numer_denom()[0];model=defects+[quad,relation];base='ring R=0,(hh,ee,'+','.join(map(str,vars))+'),dp;short=0;option(redSB);\n';source=base+'ideal J='+','.join(map(ser_native,generators))+',hh*('+ser_native(P)+')-1,ee*eta-1;print("ORIGINAL_NONZERO_GLOBAL_INPUT_READY");ideal G=slimgb(J);print("ORIGINAL_NONZERO_GLOBAL_QQ_BASIS_READY");print(ncols(G));print(dim(G));ideal M='+','.join(map(ser_sym,model))+',hh*('+ser_native(P)+')-1,ee*eta-1;ideal A=reduce(M,G);int j;int valid=1;for(j=1;j<=ncols(A);j++){if(A[j]!=0){valid=0;print(j);print(A[j]);}}if(valid==1){print("ORIGINAL_NONZERO_MODEL_NECESSITY_PASS");ideal GM=slimgb(M);ideal B=reduce(J,GM);for(j=1;j<=ncols(B);j++){if(B[j]!=0){valid=0;print(j);print(B[j]);}}if(valid==1){print("ORIGINAL_NONZERO_GLOBAL_MODEL_IDEAL_EQUALITY_PASS");}}quit;\n';path=Path('work/2891_original_nonzero_global_QQ_model.sing');path.write_text(source);print('NONZERO_ORIGINAL_GLOBAL_QQ_SOURCE_READY',len(generators),path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);good=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'ORIGINAL_NONZERO_GLOBAL_MODEL_IDEAL_EQUALITY_PASS'in rr.stdout.splitlines();out={'status':'PASS_COMPLETE_GLOBAL_ORIGINAL_NONZERO_CANDIDATE_IDEAL'if good else'NOT_MODEL_EQUALITY_OR_CAS_FAILURE','source':source,'output':rr.stdout,'stderr':rr.stderr,'model_defects':list(map(str,defects)),'model_quadric':str(quad),'model_U0_relation':str(relation),'seconds':time.monotonic()-start};print('GLOBAL_ORIGINAL_NONZERO_RESULT',good,rr.stdout[-4000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:out={'status':'TIMEOUT_NO_GLOBAL_NONZERO_COVERAGE_RESULT','source':source,'partial_stdout':str(exc.stdout),'seconds':time.monotonic()-start};print('GLOBAL_ORIGINAL_NONZERO_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2891_original_nonzero_global_QQ_model.json').write_text(json.dumps(out,indent=2)+'\n')
