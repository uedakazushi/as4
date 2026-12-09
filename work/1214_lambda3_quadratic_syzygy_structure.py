import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');R=D['ring'];v=D['variables'];sv=D['symbols'];Q=[R.from_expr(s.sympify(q,locals={str(x):x for x in sv}))for q in json.loads(Path('work/1212_lambda3_quadratic_candidates.json').read_text())['quadratics']];polys=[q*x for q in Q for x in v];mons=sorted({m for p in polys for m in p.monoms()});idx={m:j for j,m in enumerate(mons)};rows=[]
for p in polys:
 row=[s.QQ.zero]*len(mons)
 for m,co in p.terms():row[idx[m]]=co
 rows.append(row)
M=DM(rows,(len(rows),len(mons)),s.QQ);ns=M.transpose().nullspace().to_Matrix();S=s.Matrix(5,ns.rows,lambda j,k:sum(ns[k,j*15+a]*sv[a]for a in range(15)));print('LINEAR_SYZYGY_DIM',S.cols,flush=True);print('QUADRIC_RANKS',[s.hessian(q.as_expr(),sv).rank()for q in Q],flush=True);assert S.cols==5;assert(s.Matrix([[q.as_expr()for q in Q]])*S).applyfunc(s.expand)==s.zeros(1,5);hs=s.symbols('h:25');H=s.Matrix(5,5,hs);T=S*H;eq=[]
for j in range(5):
 for k in range(j,5):eq.extend(s.Poly(s.expand(T[j,k]+T[k,j]),*sv).coeffs())
N=s.linsolve(eq,hs);sol=next(iter(N));params=set().union(*[a.free_symbols for a in sol])-set(sv);print('SKEW_SYZYGY_PARAMETERS',params,flush=True);subs={a:s.Integer(1)for a in params};HH=s.Matrix(5,5,[a.subs(subs)for a in sol]);assert HH.det()!=0;B=(S*HH).applyfunc(s.expand);assert B+B.T==s.zeros(5);pfs=[]
for missing in range(5):
 ids=[a for a in range(5)if a!=missing];a,b,c,d=ids;pfs.append(s.expand(B[a,b]*B[c,d]-B[a,c]*B[b,d]+B[a,d]*B[b,c]))
ratios=[s.cancel(pfs[j]/Q[j].as_expr())for j in range(5)];assert all(not q.free_symbols for q in ratios);print('PFAFFIAN_RATIOS',ratios,flush=True);report={'status':'QQexactstructureofconditionalfiveQ','skew_matrix':[[str(a)for a in row]for row in B.tolist()],'Pfaffian_ratios':list(map(str,ratios)),'common_radical':[list(map(str,a))for a in s.Matrix.vstack(*[s.hessian(q.as_expr(),sv)for q in Q]).nullspace()]};Path('work/1214_lambda3_quadratic_syzygy_structure_report.json').write_text(json.dumps(report,indent=2)+'\n')
