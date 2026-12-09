import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_lambda2');n=s.Symbol('n');vals={int(j):s.sympify(co,locals={'n':n})for j,co in json.loads(Path('research_inputs/scalar_quarter_finite_three_simple_lambda2_main_candidates.json').read_text())[0].items()};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]).applyfunc(s.expand);points=[s.Matrix([s.sympify(co)for co in pp])for pp in json.loads(Path('work/1131_lambda2_rational_points.json').read_text())];points=[p.applyfunc(lambda x:s.simplify(x/p[-1]))for p in points]
for j,p in enumerate(points):
 M=s.Matrix(6,4,lambda q,k:sum(p[a]*R[4*a+k,q].subs(n,0)for a in range(4)));null=DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I).nullspace().to_Matrix();assert null.rows==1;target=s.Matrix(list(null[0,:])).applyfunc(lambda x:s.simplify(x/null[0,3]));print('POINT',j,'MAP',[k for k,p in enumerate(points)if p==target],list(map(str,target)),flush=True)
# Pick a=h+t and test the two possible rotations of its four-point orbit.
t=s.Symbol('t');u,v,uu,vv,U,V=s.symbols('u v uu vv U V');h=s.Rational(3,2)-2*n;L=s.I*(2*n-1)*(4*n-1)/2
for eps in(1,-1):
 ell=[h+t,u,v,1];mm=[h+eps*s.I*t,uu,vv,1];equations=[]
 for j in range(6):
  expr=s.expand(sum(ell[a]*mm[b]*R[4*a+b,j]for a in range(4)for b in range(4)));expr=expr.subs(u*vv,U).subs(v*uu,V);equations.append(expr)
 M,b=s.linear_eq_to_matrix(equations,(u,v,uu,vv,U,V));dm=DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I.frac_field(n,t));print('EPS',eps,'DET',s.factor(dm.det().as_expr()),flush=True)
 if dm.det()==0:continue
 sol=(dm.inv()*DomainMatrix.from_Matrix(b).convert_to(dm.domain)).to_Matrix();modulus=s.Poly(t*t-L,t,domain=s.QQ_I.frac_field(n))
 def red(co):
  num,den=s.cancel(co).as_numer_denom();a=s.Poly(num,t,domain=modulus.domain);b=s.Poly(den,t,domain=modulus.domain);return s.factor((a*b.invert(modulus)).rem(modulus).as_expr())
 sol=sol.applyfunc(red)
 if red(sol[4]-sol[0]*sol[3])!=0 or red(sol[5]-sol[1]*sol[2])!=0:print('WRONG_ROTATION',eps,flush=True);continue
 print('POINTFORMULA',eps,list(map(str,sol[:4])),flush=True);Path('work/1138_lambda2_point_formula.json').write_text(json.dumps({'rotation':eps,'L':str(L),'point':[str(h+t),str(sol[0]),str(sol[1]),'1'],'nextpoint':[str(h+eps*s.I*t),str(sol[2]),str(sol[3]),'1']},indent=2)+'\n');break
