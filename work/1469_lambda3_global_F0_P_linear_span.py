import sys,json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_polynomial_span import certify_polynomial_span
D=build_model(False,'simple3_lambda3');v=D['symbols'];keep=[j for j in range(15)if j!=6];R,*rv=ring([v[j]for j in keep],s.QQ);loc=dict(zip(map(str,v),v));su={v[6]:v[1]-v[0]};Q=[]
for name in('odd_quadratics','even_quadratics'):
 rec=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+name+'.json').read_text());Q.extend(R.from_expr(s.expand(s.sympify(q,locals=loc).subs(su)))for q in rec['quadratic_polynomials'])
P=R.from_expr(s.expand(D['pfaffian'].as_expr().subs(su)));sources=[q*x for q in Q for x in rv];mons=sorted({m for q in sources+[P]for m in q.monoms()});idx={m:j for j,m in enumerate(mons)};prime=1009
def row(q):
 ans=[0]*len(mons)
 for m,co in q.terms():cc=s.QQ.to_sympy(co);ans[idx[m]]=int(cc.p)*pow(int(cc.q)%prime,-1,prime)%prime
 return ans
M=nmod_mat([row(q)for q in sources],prime);E,rank=M.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=row(P);rem=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],prime)*E;member=not any(rem[0,j]for j in range(rem.ncols()));print('GLOBAL_F0_P_LINEAR_SPAN',member,'RANK',rank,'SHAPE',len(sources),len(mons),flush=True);report={'scope':'F=v0-v1+v6zero,noassumptiononlowproduct;boundedQQspansearch','member':member,'rank':rank}
if member:report['certificate']=certify_polynomial_span(sources,[P]);print('GLOBAL_F0_P_FULL_QQ_PASS',flush=True)
Path('work/1469_lambda3_global_F0_P_linear_span_report.json').write_text(json.dumps(report,indent=2)+'\n')
