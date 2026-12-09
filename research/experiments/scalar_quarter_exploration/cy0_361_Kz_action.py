import json,sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
a,b,c,d=Y;rec=json.load(open('work/361_D1_sq_Kz_pf.json'));vv=s.symbols('xi:7');p,q,h,A,C,R,X=s.symbols('p q h A C R X');Cs=s.Matrix(rec['Cr']).subs({vv[6]:1,vv[3]:0,vv[4]:0,vv[1]:p,vv[2]:q,vv[5]:h,vv[0]:-p*h},simultaneous=True).applyfunc(s.expand)
B=s.Matrix.hstack(*[tensor_quad(s.sympify(f))for f in rec['U']],*K)*s.diag(*([1]*5+[s.I]*6));rows=list(B.T.rref()[1]);left=B[rows,:].inv();P=s.Matrix([[A,R,0,0],[0,A,0,0],[0,X,C,0],[0,-X,0,C]]);QB=s.kronecker_product(P,P)*B;G=left*QB[rows,:];assert (B*G-QB).applyfunc(s.expand)==s.zeros(16,11);T=(G*Cs*G.T).applyfunc(s.expand);xi=[s.factor(T[j,k])for j,k in rec['real_coordinate_indices']];norm=xi[6];pn,qn,hn=[s.cancel(xi[j]/norm)for j in [1,2,5]];assert xi[3]==xi[4]==0 and s.cancel(xi[0]/norm+pn*hn)==0
print('SCALE',s.factor(norm));print('PNEW',s.factor(pn));print('QNEW',s.factor(qn));print('HNEW',s.factor(hn));print('UNIT_SHEAR',[s.factor(e.subs({A:1,C:1}))for e in [pn,qn,hn]])
Path='work/361_Kz_action.json';json.dump({'scale':str(norm),'p':str(pn),'q':str(qn),'h':str(hn)},open(Path,'w'),indent=2)
