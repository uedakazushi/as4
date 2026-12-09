import json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from flint import nmod_mat
r,l=s.symbols('r ell');data=json.loads(Path('work/1430_lambda3_onezero_finite_generic_data.json').read_text());vv=s.symbols(' '.join(data['free']));loc={str(q):q for q in[r,l]+list(vv)};R,*_=ring(list(vv),s.QQ)
def convert(q):return R.from_expr(s.cancel(s.sympify(q,locals=loc).subs({r:2,l:3})))
Q=[convert(q)for q in data['constraints']];P=convert(data['P']);sources=[q for q in Q if q and max(map(sum,q.monoms()))<=3];mons=sorted({m for q in sources+[P]for m in q.monoms()});prime=1009
def row(q):
 out=[]
 for m in mons:c=s.QQ.to_sympy(q.get(m,R.domain.zero));out.append(int(c.p)*pow(int(c.q)%prime,-1,prime)%prime)
 return out
M=nmod_mat([row(q)for q in sources],prime);E,rank=M.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=row(P);rem=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],prime)*E;member=not any(rem[0,j]for j in range(rem.ncols()));print('ONEZERO_P_CUBIC_SPAN_SAMPLE',member,'SHAPE',len(sources),len(mons),'RANK',rank,flush=True);Path('work/1444_lambda3_onezero_P_cubic_span_report.json').write_text(json.dumps({'scope':'Finitefieldonesamplediscoveryonly','member':member,'rank':rank,'shape':[len(sources),len(mons)]},indent=2)+'\n')
