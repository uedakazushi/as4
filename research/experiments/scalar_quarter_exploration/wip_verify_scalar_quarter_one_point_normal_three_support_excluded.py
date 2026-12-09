"""All-parameter affine low/high certificates for the normal m3 reduced-point case."""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_reduced_point_normal_core import *
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_normal_three_support_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text())
var,U,C,M,const=low_system();assert M.shape==(175,39)and not any(v.free_symbols for v in M)
N=s.Matrix(proof['low_N']);part=s.Matrix(proof['low_part']);assert N.shape==(19,39)and part.shape==(39,1)
assert(M*N.T).applyfunc(s.expand)==s.zeros(175,19)and(M*part+const).applyfunc(s.expand)==s.zeros(175,1)
rr,cc=proof['low_constraint_rows'],proof['low_constraint_cols'];assert len(rr)==len(cc)==20
md=DomainMatrix.from_Matrix(M[rr,cc]).convert_to(s.QQ_I).det();assert md!=0 and s.expand(s.QQ_I.to_sympy(md)-s.sympify(proof['low_constraint_det']))==0
kd=DomainMatrix.from_Matrix(N[:,proof['low_kernel_cols']]).convert_to(s.QQ_I).det();assert kd!=0 and s.expand(s.QQ_I.to_sympy(kd)-s.sympify(proof['low_kernel_det']))==0
co=s.symbols('z0:19');sol=part+N.T*s.Matrix(co);sub=dict(zip(var,sol));Cs=C.subs(sub,simultaneous=True).applyfunc(s.expand);AA=Cs[1:5,1:5];BB=Cs[1:5,5:11];E=(Cs[5:11,5:11]+BB.T*AA.inv()*BB).applyfunc(s.expand)
linear=[E[j,k]for j,k in combinations(range(5),2)if E[j,k]!=0 and s.Poly(E[j,k],*co).total_degree()<=1];assert len(linear)==4
ch={s.sympify(k):s.sympify(v)for k,v in proof['linear_specialization'].items()};assert set(ch)=={co[11],co[12],co[14],co[15]}
piv=list(ch);LL=s.Matrix(linear).jacobian(piv);assert not any(v.free_symbols for v in LL)and LL.det()!=0;assert(s.Matrix(linear)-LL*s.Matrix([z-ch[z]for z in piv])).applyfunc(s.expand)==s.zeros(4,1)
sol=sol.subs(ch,simultaneous=True).applyfunc(s.expand);sub=dict(zip(var,sol));G1=s.expand(U[3].subs(sub,simultaneous=True));G2=s.expand(U[4].subs(sub,simultaneous=True));assert not G1.has(a)and not G2.has(a)
Cs=C.subs(sub,simultaneous=True).applyfunc(s.expand);ff=s.symbols('f0:18');F=[sum(v*m for v,m in zip(ff[6*j:6*j+6],MON))for j in range(3)];fullU=[b*a+F[0],b*c+F[1],b*d+F[2],G1,G2];full=constraint(fullU,Cs);assert full[LOW,:]==s.zeros(175,1);high=full[HIGH,:];H=high.jacobian(ff);hc=high.subs(dict.fromkeys(ff,0));assert(high-H*s.Matrix(ff)-hc).applyfunc(s.expand)==s.zeros(81,1)
Fsol=s.Matrix(proof['high_F']).applyfunc(s.expand);assert Fsol.shape==(18,1)and not any(v.free_symbols.intersection(ff)for v in Fsol);assert(H*Fsol+hc).applyfunc(s.expand)==s.zeros(81,1)
pars=[z for z in co if z not in ch];rows,cols=proof['high_constraint_rows'],proof['high_constraint_cols'];assert len(rows)==len(cols)==18
# Every saved pivot is a nonzero ground Gaussian; the determinant is a constant.
dom=s.QQ_I.poly_ring(*pars);B=DomainMatrix.from_Matrix(H[rows,cols]).convert_to(dom).to_list();det=dom.one
while B:
 p=B[0][0];assert p and p.is_ground;det*=p;inv=dom.exquo(dom.one,p);top=B[0];n=len(B);B=[[B[i][j]-B[i][0]*inv*top[j]if B[i][0]and top[j]else B[i][j]for j in range(1,n)]for i in range(1,n)]
assert not dom.to_sympy(det).free_symbols and s.expand(dom.to_sympy(det)-s.sympify(proof['high_constraint_det']))==0
assert Fsol[6]==0 and Fsol[12]==0
actual=[s.expand(q.subs(dict(zip(ff,Fsol)),simultaneous=True))for q in fullU];point={a:1,b:-Fsol[0],c:0,d:0};assert all(s.expand(q.subs(point,simultaneous=True))==0 for q in actual)
for dep in ['scalar_quarter_three_syzygy_support_point','scalar_quarter_one_point_reduced_decomposable_reduction']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Reduced one-point,c1 scalar Nakayama +/-i,syzygy support dimension3,commutator plane equal to gradient plane of im(SS).','low_affine_shape':[175,39],'low_affine_dimension':19,'necessary_linear_Schur_constraints':4,'high_affine_shape':[81,18],'high_constraint_minor':proof['high_constraint_det'],'high_solution_unique_for_all_15_parameters':True,'forced_coefficients':['[a²]F1=0','[a²]F2=0'],'conclusion':'A second distinct base point is forced, so the entire normal configuration is excluded.','limitations':['The contains/general configurations and support dimension4 remain; independent audit,novelty and global classification incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: normal m3 configuration forces a second distinct base point for all parameters')
