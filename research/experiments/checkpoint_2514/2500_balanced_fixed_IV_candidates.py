"""Original rank-six candidate elimination for Q=bc+a²; AS remains separate."""
import sys,json,itertools,time,os
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_nonreduced_211_cas import replay
start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);values={x:1,y:0,u:0,w:0};N=s.Matrix([[s.sympify(c,locals={str(p):p for p in [x,y,u,w]}).subs(values)for c in row]for row in r['polynomial_kernel']]);v=s.symbols('v:12');C=s.zeros(12)
for row,(i,j)in zip(N.tolist(),PAIRS):C[i,j]=sum(co*vv for co,vv in zip(row,v));C[j,i]=-C[i,j]
@lru_cache(None)
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1 if j%2==0 else 1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
P=pf(tuple(range(6)));polys=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];print('FIXED_IV_ORIGINAL_PF_READY','P',str(P),'TERMS',[len(s.Poly(q,*v).terms())for q in polys],'SECONDS',time.monotonic()-start,flush=True)
def singular(expr):
 terms=[]
 for exponents,co in s.Poly(expr,*v,domain=s.QQ).terms():
  term='('+str(co)+')'
  for vv,exponent in zip(v,exponents):
   if exponent:term+='*('+str(vv)+'^('+str(exponent)+'))'
  terms.append(term)
 return '+'.join(terms)if terms else'0'
script='ring r=0,('+','.join(map(str,v))+',h),dp;\nideal I='+','.join(map(singular,polys))+',h*('+singular(P)+')-1;\nideal G=std(I);\nideal R=reduce(I,G);for(int j=1;j<=ncols(R);j++){if(R[j]!=0){ERROR("SourceReduction");}}\nprint("FIXED_IV_BASIS_BEGIN");print(G);print("FIXED_IV_BASIS_END");print("DIMENSION");print(dim(G));print("FIXED_IV_EXACT_ORIGINAL_CANDIDATES_PASS");quit;\n';Path('work/2500_balanced_fixed_IV_candidates.sing').write_text(script)
try:
 out=replay(script,'2500_balanced_fixed_IV_candidates','scalar_quarter_Kronecker_samples_discovery','FIXED_IV_EXACT_ORIGINAL_CANDIDATES_PASS',timeout=300,return_stdout=True);print(out['stdout'],flush=True);report={'status':'PASS_CANDIDATE_ELIMINATION_ONLY','scope':'Qbc+a² original fifteen borderPfaffians with Punit; no ASregularity or whole classification claim','replay':out}
except Exception as exc:report={'status':'UNRESOLVED','reason':type(exc).__name__+':'+str(exc)[-1500:]};print(report,flush=True)
Path('work/2500_balanced_fixed_IV_candidates.json').write_text(json.dumps(report,indent=2)+'\n')
