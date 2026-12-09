import sys,pickle,sympy as s
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField
D,z,N,L,qc,low,LOW=pickle.load(open('work/cy0_248_alpha_polynomial.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D
Q=sum((mat*g**mon[0]*z**mon[1] for mon,mat in qc.items()),s.zeros(3));K=FractionField([lam,p,q,g,z]);ms=[[K.from_sympy(M[i,j]) for j in range(3)] for i in range(3)];ns=[[K.from_sympy(N[i,j]/s.I) for j in range(3)] for i in range(3)];ls=[[K.from_sympy(L[i,j]/s.I) for j in range(3)] for i in range(3)];qs=[[K.from_sympy(Q[i,j]) for j in range(3)] for i in range(3)]
def detstar(a,b,c):
 # order a, b+3, c+3; off-diagonal top/lower blocks carry I.
 aa=ms[a][a];bb=ls[a][b];cc=ls[a][c];dd=ns[b][a];ee=qs[b][b];ff=qs[b][c];gg=ns[c][a];hh=qs[c][b];ii=qs[c][c]
 return aa*(ee*ii-ff*hh)+bb*(dd*ii-ff*gg)-cc*(dd*hh-ee*gg)
ld={str(v):v for v in [lam,p,q,g,z]};stars=[]
for abc in [(0,0,1),(1,0,2),(2,1,2)]:
 val=detstar(*abc);num=s.factor(s.sympify(str(val.n),locals=ld));den=s.factor(s.sympify(str(val.d),locals=ld));stars.append(num/den);print('STAR',abc,s.count_ops(num),num if s.count_ops(num)<300 else 'large','DEN',den,flush=True)
pickle.dump((D,z,N,L,Q,LOW,stars),open('work/cy0_248_alpha_stars_native.pkl','wb'))
