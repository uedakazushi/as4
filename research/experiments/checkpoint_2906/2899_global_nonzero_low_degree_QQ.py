from pathlib import Path
import json,time,sys,itertools,sympy as s,os,subprocess
from functools import lru_cache
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();xi,eta,t=s.symbols('xi eta t',real=True);U=list(s.symbols('u0:11'));vars=U+[xi,eta];ctx=fmpq_mpoly_ctx.get(tuple(map(str,vars)),ordering='lex');g=ctx.gens();oldctx=fmpq_mpoly_ctx.get(tuple(['v'+str(k)for k in range(12)]+['xi','eta']),ordering='lex');d=json.loads(Path('work/2890_adapted_nonzero_candidate_kernel.json').read_text());T=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['compact_change_from_reduced']]);assert s.cancel(T.det())==1

def param_poly(c):
 out={}
 for(a,b),co in s.Poly(c,xi,eta,domain=s.QQ).terms():out[(0,)*11+(a,b)]=fmpq(str(co))
 return ctx.from_dict(out)
linear=[]
for i in range(12):linear.append(sum((param_poly(T[i,j])*(g[j]if j<11 else ctx.constant(1))for j in range(12)),ctx.constant(0)))
powers=[[ctx.constant(1),c,c*c,c*c*c]for c in linear];parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());necessary=[];seen=set()
for record in parent['nonzero_chart_equations']:
 poly=fmpq_mpoly(record['divided_equation'],oldctx);answer=ctx.constant(0)
 for m,c in poly.to_dict().items():
  term=c*g[-2]**int(m[-2])*g[-1]**int(m[-1])
  for j in range(12):
   if m[j]:term*=powers[j][int(m[j])]
  answer+=term
 if not answer:continue
 e=int(min(m[-1]for m in answer.to_dict()));answer=answer//g[-1]**e;answer=answer/answer.leading_coefficient();key=str(answer)
 if key not in seen:seen.add(key);necessary.append(answer)
print('TRANSFORMED_PROVED_CUBIC_EQUATIONS',len(necessary),sum(len(p)for p in necessary),time.monotonic()-start,flush=True)
N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);C=[[ctx.constant(0)for j in range(12)]for i in range(12)]
for co,(i,j)in zip(N*s.Matrix(U+[s.Integer(1)]),PAIRS):
 pp=s.Poly(s.cancel(eta*co),*vars,domain=s.QQ);co=ctx.from_dict({m:fmpq(str(c))for m,c in pp.terms()});C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),ctx.constant(0))
P=pf(tuple(range(6)));border=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)]
def ser(poly):return '+'.join('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(vars,m)if e)for m,c in poly.to_dict().items())or'0'
def ser_sym(poly):return '+'.join('('+str(c)+')'+''.join('*('+str(v)+'^'+str(e)+')'for v,e in zip(vars,m)if e)for m,c in s.Poly(poly,*vars,domain=s.QQ).terms())or'0'
quad=U[9]**2+xi*U[9]+eta;f0=s.sympify(d['candidate_remaining_U0'],locals={'xi':xi,'eta':eta,'t':t}).subs(t,U[9]);model=[U[j]for j in d['defect_indices']]+[quad,s.cancel(U[0]-f0).as_numer_denom()[0]];source='ring R=0,(hh,ee,'+','.join(map(str,vars))+'),dp;short=0;option(redSB);ideal J='+','.join(ser(c)for c in necessary+border)+',hh*('+ser(P)+')-1,ee*eta-1;print("LOW_DEGREE_GLOBAL_INPUT_READY");ideal G=slimgb(J);print("LOW_DEGREE_GLOBAL_QQ_BASIS_READY");print(ncols(G));print(dim(G));ideal M='+','.join(map(ser_sym,model))+',hh*('+ser(P)+')-1,ee*eta-1;ideal A=reduce(M,G);int j;int valid=1;for(j=1;j<=ncols(A);j++){if(A[j]!=0){valid=0;print("NONZERO_MODEL_CONDITION");print(j);print(size(A[j]));if(size(A[j])<100){print(A[j]);}}}if(valid==1){print("GLOBAL_NONZERO_MODEL_NECESSITY_PASS");ideal GM=slimgb(M);ideal B=reduce(J,GM);for(j=1;j<=ncols(B);j++){if(B[j]!=0){valid=0;print(j);print(size(B[j]));}}if(valid==1){print("GLOBAL_NONZERO_LOW_DEGREE_IDEAL_EQUALITY_PASS");}}quit;\n';path=Path('work/2899_global_nonzero_low_degree_QQ.sing');path.write_text(source);print('LOW_DEGREE_GLOBAL_QQ_SOURCE_READY',path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);good=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'GLOBAL_NONZERO_LOW_DEGREE_IDEAL_EQUALITY_PASS'in rr.stdout.splitlines();out={'status':'PASS_GLOBAL_ORIGINAL_NONZERO_CANDIDATE_COVERAGE'if good else'NOT_MODEL_EQUALITY_OR_CAS_FAILURE','source':source,'output':rr.stdout,'stderr':rr.stderr,'proved_cubic_count':len(necessary),'original_border_Pfaffians':15,'seconds':time.monotonic()-start};print('LOW_DEGREE_GLOBAL_QQ_RESULT',good,rr.stdout[-4000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:out={'status':'TIMEOUT_NO_GLOBAL_NONZERO_COVERAGE_RESULT','source':source,'partial_stdout':str(exc.stdout),'proved_cubic_count':len(necessary),'seconds':time.monotonic()-start};print('LOW_DEGREE_GLOBAL_QQ_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2899_global_nonzero_low_degree_QQ.json').write_text(json.dumps(out,indent=2)+'\n')
