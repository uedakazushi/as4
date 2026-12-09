"""Exact flag cover and dependency assembly for the one-support D1 plane net."""
import json
from pathlib import Path
import sympy as s
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];a,b,c,d=Y
B,C,X,lam,k,p,q=s.symbols('B C X lam k p q');plane=[c*c,d*d,b*(c+d)];Z=s.Matrix.hstack(*map(tensor_quad,plane));trans=[s.expand(f.subs({b:B*b+X*(c-d),c:C*c,d:C*d},simultaneous=True))for f in plane];T=s.Matrix([[C*C,0,X*C],[0,C*C,-X*C],[0,0,B*C]]);assert Z*T==s.Matrix.hstack(*map(tensor_quad,trans))and s.expand(T.det()-B*C**5)==0
assert Z*s.Matrix([[0,1,0],[1,0,0],[0,0,1]])==s.Matrix.hstack(*[tensor_quad(f.subs({c:d,d:c},simultaneous=True))for f in plane])
e=s.Matrix([0,1,-1]);f=s.Matrix([0,1,1]);bb=s.Matrix([1,0,0]);ell=s.Matrix([0,1,k]);g=s.Matrix([1,p,q]);shear=(q-k*p)/(k+1);h=(p+q)/(k+1);L=s.Matrix([[1,0,0],[shear,1,0],[-shear,0,1]]);assert(L*s.Matrix.hstack(ell,g)-s.Matrix.hstack(ell,bb)*s.Matrix([[1,h],[0,1]])).applyfunc(s.cancel)==s.zeros(3,2)
assert s.Matrix.hstack(e,f)==s.Matrix([[0,0],[1,0],[0,1]])*s.Matrix([[1,1],[-1,1]])
LL=s.diag(lam,1,1);assert LL*s.Matrix.hstack(e,bb+lam*f)==s.Matrix.hstack(e,bb+f)*s.diag(1,lam)
base='scalar_quarter_one_point_mixed_axis_net_';deps=[base+'square_flags_complete',base+'transverse_cd_excluded',base+'balanced_squarefree_flag_excluded',base+'direction_squarefree_flags_excluded']
for slug in deps:assert json.loads((ROOT/'certificates'/f'{slug}_certificate.json').read_text())['status']=='PASS'
slug=base+'complete';report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point base support,one supporting plane restriction D1=<c²,d²,b(c+d)>,including nonreduced structures.','conclusion':'All square-containing and all square-free flags,lift coefficients,and special values are excluded.','squarefree_flag_cover':['W=<c,d>','W=<c-d,b+c+d>','W=<b,c+kd>,including the d-axis by exchange'],'dependencies':deps,'limitations':['R0,R1 and all-plane restriction dimension>=4 remain.','Independent audit,novelty and global classification remain incomplete.']};(ROOT/'certificates'/f'{slug}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full exclusion of every lift of the one-support mixed-axis plane net')
