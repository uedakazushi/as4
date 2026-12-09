import sys,pickle,sympy as s
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField
from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,z,pv,qv,N,L=pickle.load(open('work/cy0_248_Fzero_NL.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D;aa,w=s.symbols('aa w')
def square(ex):
 ex=s.cancel((alpha*ex).subs(z,w/alpha**2));n,de=ex.as_numer_denom();po=s.Poly(n,alpha);pd=s.Poly(de,alpha);assert all(m[0]%2==0 for m,c in po.terms()+pd.terms());return s.cancel(sum(c*aa**(m[0]//2) for m,c in po.terms())/sum(c*aa**(m[0]//2) for m,c in pd.terms()))
NT=N.applyfunc(square);LT=L.applyfunc(square);K=FractionField([lam,theta,aa,g,w]);ld={str(v):v for v in [lam,theta,aa,g,w]};la,th,aval,gg=[K.from_sympy(v) for v in [lam,theta,aa,g]];pp,qq=[K.from_sympy(v) for v in [pv,qv]];dd=pp*qq-1;kk=[1-qq,1-pp,dd];nn=[[K.from_sympy(NT[i,j]) for j in range(3)] for i in range(3)];ll=[[K.from_sympy(LT[i,j]) for j in range(3)] for i in range(3)];hi=[[K.zero,K.zero,K(-2)/(la+1)],[K.zero,K(2)/la,K.zero],[K(2),K.zero,K.zero]]
def transpose(m):return [list(r) for r in zip(*m)]
def mul(a,b):return [[sum((a[i][k]*b[k][j] for k in range(3)),K.zero) for j in range(3)] for i in range(3)]
tar=[[K.zero,K.zero,gg],[K.zero,(la+1)/8-gg,K.zero],[gg-la/8,K.zero,K.zero]];prod=mul(mul(transpose(nn),hi),ll);bb=[[tar[i][j]-prod[i][j]/aval for j in range(3)] for i in range(3)];ti=[[K.zero,K.zero,K.one/(gg-la/8)],[K.zero,K.one/((la+1)/8-gg),K.zero],[K.one/gg,K.zero,K.zero]];rr=mul(bb,ti);trr=sum((rr[i][i] for i in range(3)),K.zero)/2;vv=[[rr[i][j]-(trr if i==j else K.zero) for j in range(3)] for i in range(3)];units=[lam,lam+1,theta,theta-lam,lam**2+theta,aa,4*aa+1,g,8*g-lam,8*g-lam-1];es=[]
for i in range(3):
 for j in range(2):
  val=vv[i][j]*kk[2]-vv[i][2]*kk[j];ex=s.sympify(str(val.n),locals=ld);f=core(ex,units)
  if f!=0 and f not in es:es.append(f)
  print('EQ',i,j,s.factor(f),flush=True)
pickle.dump((D,theta,aa,w,NT,LT,es,units),open('work/cy0_248_Fzero_invertible_identity.pkl','wb'));print('GENERIC_GB_START',flush=True);GB=s.groebner(es,w,aa,g,domain=s.QQ.frac_field(lam,theta),order='grevlex');print('GENERIC_GB',list(GB),flush=True)
