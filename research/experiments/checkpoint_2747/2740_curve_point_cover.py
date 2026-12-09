import sys,json,time,itertools
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
start=time.monotonic()
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.py').read_text();src=src[:src.index('D=s.Poly')];src=src.replace("ROOT=Path(__file__).resolve().parents[1]","ROOT=Path.cwd()")
exec(compile(src,'<original_curve>','exec'),globals())
print('ORIGINAL_CURVE_RELATIONS_READY',time.monotonic()-start,flush=True)
Path('work/2740_curve_R_W.json').write_text(json.dumps({'R':[[str(K.to_sympy(co))for co in row]for row in relations.to_list()],'W':[str(K.to_sympy(co))for co in W]}))
h2=x**3+x*x-x-9;tp=(h2+16+s.I*h2)/(4*(x*x-1));tm=(h2+16-s.I*h2)/(4*(x*x-1));p1,p2,q1,q2=s.symbols('p1 p2 q1 q2');pp=[1,p1,p2,tp];qq=[1,q1,q2,tm];mons=[p1*q1,p1*q2,p2*q1,p2*q2,p1,p2,q1,q2,1]
polys=[s.Poly(sum(pp[j]*qq[i]*K.to_sympy(relations[i*4+j,k])for i in range(4)for j in range(4)),p1,p2,q1,q2,domain=K)for k in range(6)]
mat=DM([[p.coeff_monomial(m)for m in mons]for p in polys],(6,9),K)
null=mat.extract(range(6),range(4)).transpose().nullspace();print('BILINEAR_LEFT_NULL',null.shape,flush=True);lin=null*mat;assert lin.extract(range(null.shape[0]),range(4)).is_zero_matrix
L=lin.extract(range(2),[4,6]);inv=L.inv();rhs=lin.extract(range(2),[5,7,8]);sol=-inv*rhs
sub={p1:sum(K.to_sympy(sol[i,j])*v for j,v in enumerate([p2,q2,1]))for i in []}
sub={p1:sum(K.to_sympy(sol[0,j])*v for j,v in enumerate([p2,q2,1])),q1:sum(K.to_sympy(sol[1,j])*v for j,v in enumerate([p2,q2,1]))}
print('LINEAR_P1_Q1', {str(k):s.factor(v,extension=s.I)for k,v in sub.items()},flush=True)
quad=[s.Poly(p.as_expr().subs(sub),p2,q2,domain=K)for p in polys];qm=[p2*p2,p2*q2,q2*q2,p2,q2,1];MM=DM([[p.coeff_monomial(m)for m in qm]for p in quad],(6,6),K);nn=MM.extract(range(6),range(3)).transpose().nullspace();LL=nn*MM
print('QUADRATIC_NULL_RANK',nn.shape,'LINEAR_RANK',LL.rank(),flush=True)
rr=LL.to_list();chosen=next(row for row in rr if row[4]);q2expr=-sum(K.to_sympy(chosen[i])*v for i,v in [(3,p2),(5,1)])/K.to_sympy(chosen[4]);q2expr=s.cancel(q2expr);print('Q2',s.factor(q2expr,extension=s.I),flush=True)
remaining=[s.Poly(p.as_expr().subs(q2,q2expr),p2,domain=K)for p in quad];G=remaining[0]
for p in remaining[1:]:G=s.gcd(G,p)
G=G.monic();assert G.degree()==2;bb,cc=G.nth(1),G.nth(0);disc=s.factor(bb*bb-4*cc,extension=s.I);print('POINT_QUADRATIC',G.as_expr(),'DISC',disc,flush=True)
out={'tp':str(s.factor(tp,extension=s.I)),'tm':str(s.factor(tm,extension=s.I)),'p1':str(s.cancel(sub[p1].subs(q2,q2expr))),'q1':str(s.cancel(sub[q1].subs(q2,q2expr))),'q2':str(q2expr),'point_quadratic':str(G.as_expr()),'b':str(bb),'c':str(cc),'disc':str(disc),'seconds':time.monotonic()-start}
Path('work/2740_curve_point_cover.json').write_text(json.dumps(out,indent=2)+'\n');print('CURVE_POINT_QUADRATIC_COVER_PASS',time.monotonic()-start,flush=True)
