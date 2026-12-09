import sys,json,itertools
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
r=next(r for r in json.load(open('certificates/scalar_quarter_line_one_projection_reduction_certificate.json'))['all32_normalized_support_kernels']if r['case']=='product_align'and r['support']==[0,0,0]);B0=s.Matrix(r['B']);tt=s.symbols('t:7');t0,t1,t2,t3,t4,t5,t6=tt;Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();cb=s.Matrix(list(B0)).jacobian(tt);ix=cb.T.rref()[1];BI=cb[list(ix),:].inv();A,B,C,D,u,v=s.symbols('A B C D u v');G=s.Matrix([[A,0,0,0],[0,B,0,u],[0,0,C,v],[0,0,0,D]])
P=s.kronecker_product(G,G)*Z;T=ZI*P[list(rows),:];assert P==Z*T;BN=(T*B0*T.T).applyfunc(s.expand);new=(BI*s.Matrix(list(BN))[list(ix),:]).applyfunc(s.factor);assert (BN-B0.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10);print('full action',new,flush=True)
GS=s.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]]);PS=s.kronecker_product(GS,GS)*Z;TS=ZI*PS[list(rows),:];BS=(TS*B0*TS.T).applyfunc(s.expand);swap=(BI*s.Matrix(list(BS))[list(ix),:]).applyfunc(s.factor);print('swap',swap,flush=True)
out={'full_action':list(map(str,new)),'swap':list(map(str,swap)),'charts':[]}
for name,sub in [('radical_nonzero',{t2:0,t4:0,t6:1-t5}),('both',{t2:-1,t4:1,t6:-t5}),('one',{t2:-1,t4:0,t6:-t5})]:
 B=B0.subs(sub);pp8=[pf(B.extract(I,I))for I in itertools.combinations(range(10),8)];gb=s.groebner([p for p in pp8 if p],t0,t1,t3,t5,extension=s.I);print(name,'Pf8',list(gb),flush=True);out['charts'].append({'case':name,'substitution':str(sub),'pf8':list(map(str,gb))})
open('work/273_pair_lines.json','w').write(json.dumps(out,indent=2)+'\n')
