import sys,pickle,sympy as s
sys.path.insert(0,'code');from exact_multivariate_hilbert import hilbert;from exact_gaussian_hilbert import GaussianField
sub,BB,co,GB=pickle.load(open('work/cy0_248_alpha_root0_finish.pkl','rb'));from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
lam,x,g,U,Km,A,B,C,J,D,R=setup();q=s.symbols('q');a=2*lam**2+2*lam+1;b=2*lam+1;vals={v:s.factor(c.subs(q,-1/b)) for v,c in zip(x,co)};vals[g]=0
print('COEFF',vals,flush=True);RR=R.subs(vals,simultaneous=True).applyfunc(s.cancel);assert (D.subs(vals,simultaneous=True)).applyfunc(s.cancel)==s.zeros(6)
for I in [[0,1,2],[0,3,4],[1,3,5],[2,4,5]]:
 M=B.subs(vals,simultaneous=True)[I,I];assert s.cancel(M.det())==0;print('STAR_RANK',I,M.rank(),flush=True)
K=GaussianField([lam]);relations=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]!=0] for j in range(6)];dims,ranks=hilbert(relations,K,5);print('HILBERT',dims,flush=True);pickle.dump((vals,RR,dims,ranks),open('work/cy0_248_alpha_candidate.pkl','wb'))
