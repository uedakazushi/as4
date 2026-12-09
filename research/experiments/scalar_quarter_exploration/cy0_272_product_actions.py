import sys,json,itertools
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
rs=json.load(open('certificates/scalar_quarter_line_one_projection_reduction_certificate.json'))['all32_normalized_support_kernels'];tt=s.symbols('t:5');t0,t1,t2,t3,t4=tt;A,B,C,D,u,g=s.symbols('A B C D u g');out=[]
for name,key,G,E in [('P2',('product_align',[0,1,0]),s.Matrix([[A,0,0,0],[0,B,0,u],[0,0,C,g],[0,0,0,B*B/A]]),t0*t4-t1*t2-2*t2*t2),('P3',('product_other',[0,0]),s.Matrix([[A,0,0,0],[0,A,0,0],[0,0,C,g],[0,0,0,D]]),t0*t4+t1*t3)]:
 r=next(r for r in rs if(r['case'],r['support'])==key);BB=s.Matrix(r['B']);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();cb=s.Matrix(list(BB)).jacobian(tt);ix=cb.T.rref()[1];BI=cb[list(ix),:].inv();P=s.kronecker_product(G,G)*Z;T=(ZI*P[list(rows),:]).applyfunc(s.cancel);assert (P-Z*T).applyfunc(s.cancel)==s.zeros(16,10);BN=(T*BB*T.T).applyfunc(s.cancel);new=(BI*s.Matrix(list(BN))[list(ix),:]).applyfunc(s.factor);assert (BN-BB.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.cancel)==s.zeros(10)
 print(name,'action',new,flush=True)
 pp8=[pf(BB.extract(I,I))for I in itertools.combinations(range(10),8)];gb=s.groebner([p for p in pp8 if p],*tt,extension=s.I);GE=s.groebner([E],*tt,extension=s.I);mm=[BB.extract(range(4),I).det()for I in itertools.combinations(range(10),4)];div=all(GE.reduce(s.expand(m))[1]==0 for m in mm);print('SS minors divisibleE',div,flush=True);z=s.symbols('z');sat=s.groebner(list(gb)+[z*E-1],z,*tt,extension=s.I);print('saturation',list(sat),flush=True)
 rr={'case':name,'action':list(map(str,new)),'E':str(E),'SSminors_divisibleE':div,'saturation':list(map(str,sat))}
 if name=='P3':
  GS=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,1,0],[0,0,0,1]]);PS=s.kronecker_product(GS,GS)*Z;TS=ZI*PS[list(rows),:];assert PS==Z*TS;BS=(TS*BB*TS.T).applyfunc(s.expand);ns=(BI*s.Matrix(list(BS))[list(ix),:]).applyfunc(s.factor);print('swap',ns,flush=True);rr['swap']=list(map(str,ns))
 out.append(rr)
open('work/272_product_actions.json','w').write(json.dumps(out,indent=2)+'\n')
