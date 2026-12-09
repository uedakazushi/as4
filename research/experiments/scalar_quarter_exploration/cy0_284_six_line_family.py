import sys,json,sympy as s,itertools
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pbw
x,y=s.symbols('x y');z=s.symbols('z:10');B=s.Matrix(json.load(open('work/284_six_charts.json'))[0]['B11']).subs(y,x+1).subs(dict(zip([z[0],z[1],z[2],z[3],z[5],z[7],z[9]],[1,-1,0,1,1/x,-1/x,1/x])),simultaneous=True).applyfunc(s.cancel);field=s.QQ_I.frac_field(x);D=DomainMatrix.from_Matrix(B).convert_to(field);print('generic ranks',len(D.rref()[1]),len(D.extract(range(5),range(11)).rref()[1]),flush=True);assert len(D.rref()[1])==6
A,Bg,C,Dg=Y;Z=s.Matrix.hstack(*map(tensor_quad,[A*C-A*Bg,A*Dg-A*Bg,Bg*C-A*Bg,Bg*Dg-x*A*Bg,C*Dg-(x+1)*A*Bg]),*K);w=s.Matrix(list(Z*B*Z.T));assert cyclic(w,s.I).applyfunc(s.cancel)==s.zeros(256,1)
Bp=B.subs(x,2);Zp=Z.subs(x,2);rp=Bp.rref()[1];R=Zp*Bp[:,rp];
try:print('x2 PBW',pbw(R),flush=True)
except AssertionError:print('x2 strict ordered PBW chart not applicable; not a nonregularity proof',flush=True)
old=s.Matrix(json.load(open('work/283_five_minus_point.json'))['B']);assert B.subs(x,-1)==old/4
Path('work/284_six_line_family.json').write_text(json.dumps({'B':B.tolist(),'Z':Z.tolist(),'x2_B':Bp.tolist(),'x2_R':R.tolist(),'x_minus1_equals_F5_top_divided_by_four':True},indent=2,default=str)+'\n')
