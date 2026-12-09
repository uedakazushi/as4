import json,sys,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
src=next(r for r in json.load(open('work/286_adapted_small_supports.json'))if r['case']=='edge');C=s.Matrix(src['C']);u=s.symbols('u:12');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K);D=s.diag(*([1]*5+[s.I]*6));samples=[('comp1',[0,1,2,0,2,2,0,0,0,0,0,0]),('comp2',[0,0,-2*s.I,0,-2*s.I,0,1,0,1,0,-1,1]),('comp3',[0,0,2*s.I,0,2*s.I,0,1,0,1,0,-1,1]),('comp4',[0,0,2*s.I,0,-2*s.I,0,0,0,1,0,1,1]),('comp5',[0,0,-2*s.I,0,2*s.I,0,0,0,1,0,1,1]),('comp6a',[0,0,6,0,4,0,0,0,0,0,1,1]),('comp6b',[1,0,6,0,s.Rational(7,2),0,0,1,0,0,1,1]),('cross1',[1,1,2,1,-2,1,0,3,2,-1,-1,1]),('cross2',[4,1,2,2*s.I,2,0,0,1,1,0,1,1])];out=[]
for name,vals in samples:
 sub=dict(zip(u,vals));B=(D*C.subs(sub)*D).applyfunc(s.expand);H=[s.expand(s.sympify(h).subs(sub))for h in src['H']];pf=[s.expand(s.sympify(f).subs(sub))for f in src['pf8']];rank=len(DomainMatrix.from_Matrix(B).convert_to(s.QQ_I).rref()[1]);assert not any(pf)
 piv=list(DomainMatrix.from_Matrix(B).convert_to(s.QQ_I).rref()[1]);R=Z*B[:,piv];M=s.kronecker_product(s.eye(4),R).row_join(s.kronecker_product(R,s.eye(4)));r3=len(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);print(name,'H',H,'rankB',rank,'A3',64-r3,flush=True);out.append({'case':name,'coefficients':list(map(str,vals)),'H':list(map(str,H)),'rankB':rank,'A3':64-r3,'B':B.tolist()});Path('work/289_edge_samples.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
