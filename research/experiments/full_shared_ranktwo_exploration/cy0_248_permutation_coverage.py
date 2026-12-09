import sys,pickle,itertools,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;H=A[:3,3:];xx=s.Matrix(3,3,s.symbols('t0:9'));N=H.T*xx;report=[]
for tail in itertools.permutations([1,2,3]):
 perm=[0,*tail];P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km;assert K[:3,:3]==S[:3,:3];AA=S*A*S.T;scale=s.factor(2*AA[0,5]);lp=s.factor(2*AA[1,4]/scale);CG=(K*(C+g*J)*K.T/scale).applyfunc(s.cancel);gp=s.factor(CG[0,5]);assert (CG-C.subs(lam,lp)-gp*J).applyfunc(s.cancel)==s.zeros(6)
 np=S[3:,3:]*N*K[:3,:3].T/scale;hp=(AA/scale)[:3,3:];xp=hp.T.inv()*np;st=S[:3,:3];assert (xp-st.T.inv()*xx*st.T).applyfunc(s.cancel)==s.zeros(3)
 ratio=s.factor(gp*(8*gp-lp)*(8*gp-lp-1)/(g*(8*g-lam)*(8*g-lam-1)));assert isunit(ratio,[lam,lam+1])
 report.append({'permutation':perm,'lambda_prime':str(lp),'g_prime':str(gp),'nonroot_ratio':str(ratio),'alpha_invariant':True});print(report[-1],flush=True)
# Every g root can be sent to zero. The two nonroot exceptional lines for C3
# can be sent to +1/8, where 8g+1 and 8g-2lambda-1 are units.
for gv in [0,lam/8,(lam+1)/8]:assert any(s.cancel(s.sympify(r['g_prime']).subs(g,gv))==0 for r in report)
for gv in [-s.Rational(1,8),(2*lam+1)/8]:
 hits=[r for r in report if s.cancel(s.sympify(r['g_prime']).subs(g,gv)-s.Rational(1,8))==0];assert hits;print('TO_PLUS',gv,hits[0],flush=True)
for lv in [1,-s.Rational(1,2)]:assert any(s.cancel(s.sympify(r['lambda_prime']).subs(lam,lv)+2)==0 for r in report)
pickle.dump(report,open('work/cy0_248_permutation_coverage.pkl','wb'));print('COVERAGE_PASS',flush=True)
