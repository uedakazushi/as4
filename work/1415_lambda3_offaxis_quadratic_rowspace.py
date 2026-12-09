import json,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
r,t,A,C,b=s.symbols('r s A C b');K=s.QQ.frac_field(r,t);R,aa,cc,bb=ring([A,C,b],K);loc={str(q):q for q in(r,t,A,C,b)};data=json.loads(Path('work/1377_lambda3_three_variable_reduction_data.json').read_text());Q=[];start=time.monotonic()
for j,q in enumerate(data['constraints'][:12]):
 pp=R.from_expr(s.sympify(q,locals=loc));assert all(sum(m)in(0,2)for m in pp.monoms());Q.append(pp);print('PARSED_QUAD',j,'SECONDS',time.monotonic()-start,flush=True)
mons=sorted({m for q in Q for m in q.monoms()},reverse=True);rows=[[q.get(m,K.zero)for m in mons]for q in Q];M=DM.from_list(rows,K);print('QUAD_ROWSPACE_START',M.shape,'SECONDS',time.monotonic()-start,flush=True);E,piv=M.rref(method='FF');rows=E.to_list()[:len(piv)];basis=[R.from_dict(dict(zip(mons,row)))for row in rows];print('QUAD_ROWSPACE_RANK',len(piv),'BASIS_CHARS',list(map(lambda q:len(str(q)),basis)),'SECONDS',time.monotonic()-start,flush=True)
for j,q in enumerate(basis):print('CANONICAL_QUAD',j,str(q),flush=True)
Path('work/1415_lambda3_offaxis_quadratic_rowspace_report.json').write_text(json.dumps({'scope':'NecessaryQQ(r,s)quadraticrowspaceafterfourlinearelimination;lowdenboundariesopen','basis':list(map(str,basis)),'pivots':piv,'monomials':mons,'rank':len(piv),'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
