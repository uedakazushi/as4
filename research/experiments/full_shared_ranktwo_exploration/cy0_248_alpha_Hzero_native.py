import sys,pickle,sympy as s
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField
D,z,N,L,qc,low,LOW0=pickle.load(open('work/cy0_248_alpha_polynomial.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D;theta=s.symbols('theta');Hden=lam**2*(lam+2)-(2*lam+1)*theta;pv=theta*((2*lam+1)*theta-lam**2-lam-1)/Hden;qv=lam*((lam**2+lam+1)*theta-lam*(lam+2))/(theta*Hden);print('p,q,d',s.factor(pv),s.factor(qv),s.factor(pv*qv-1),flush=True);K=FractionField([lam,theta,g,z]);ld={str(v):v for v in [lam,theta,g,z]};variables={v:K.from_sympy(v) for v in [lam,theta,g,z]};variables[p]=K.from_sympy(pv);variables[q]=K.from_sympy(qv)
from functools import lru_cache
@lru_cache(None)
def ev(ex):
 if ex in variables:return variables[ex]
 if ex.is_Rational:return K(int(ex.p))/K(int(ex.q))
 if ex.is_Add:return sum((ev(e) for e in ex.args),K.zero)
 if ex.is_Mul:
  out=K.one
  for e in ex.args:out=out*ev(e)
  return out
 if ex.is_Pow and ex.exp.is_Integer:
  n=int(ex.exp);val=ev(ex.base);out=K.one
  for _ in range(abs(n)):out=out*val
  return out if n>=0 else K.one/out
 raise ValueError(ex)
la=variables[lam];pp=variables[p];qq=variables[q];gg=variables[g];dd=pp*qq-1;kk=[1-qq,1-pp,dd];nn=[[ev(s.cancel(N[i,j]/s.I)) for j in range(3)] for i in range(3)];ll=[[ev(s.cancel(L[i,j]/s.I)) for j in range(3)] for i in range(3)]
hi=[[K.zero,K.zero,K(-2)/(la+1)],[K.zero,K(2)/la,K.zero],[K(2),K.zero,K.zero]]
def transpose(m):return [list(r) for r in zip(*m)]
def mul(a,b):return [[sum((a[i][k]*b[k][j] for k in range(3)),K.zero) for j in range(3)] for i in range(3)]
def tosym(a):return s.sympify(str(a.n),locals=ld)/s.sympify(str(a.d),locals=ld)
tar=[[K.zero,K.zero,gg],[K.zero,(la+1)/8-gg,K.zero],[gg-la/8,K.zero,K.zero]];prod=mul(mul(transpose(nn),hi),ll);tt=[[tar[i][j]+prod[i][j] for j in range(3)] for i in range(3)];assert all(not sum((kk[i]*tt[i][j] for i in range(3)),K.zero) for j in range(3));w0=((la+1)*dd*(qq*tt[0][1]-tt[1][1]+la*tt[0][2]-la*pp*tt[1][2])/la-(qq-1)*(tt[0][0]-pp*tt[1][0])+(pp-1)*(qq*tt[0][0]-tt[1][0]))/(2*(pp-1)*(qq-1));w1=la*(tt[0][0]-pp*tt[1][0]+(pp-1)*w0)/((la+1)*dd);w2=(-(qq-1)*w0+qq*tt[0][0]-tt[1][0])/((la+1)*dd);ww=[w0,w1,w2];xq=[[(qq*(tt[0][j]-ww[j])-(tt[1][j]-ww[j]))/dd for j in range(3)],[(-(tt[0][j]-ww[j])+pp*(tt[1][j]-ww[j]))/dd for j in range(3)],ww];qmat=[[-(la+1)*xq[2][j]/2 for j in range(3)],[la*xq[1][j]/2 for j in range(3)],[xq[0][j]/2 for j in range(3)]];assert qmat[0][1]==qmat[1][0] and qmat[0][2]==-qmat[2][0] and qmat[1][2]==qmat[2][1];low1=mul(mul(transpose(ll),transpose(hi)),qmat);low=[[low1[i][j]+low1[j][i] for j in range(3)] for i in range(3)];NN=s.Matrix([[tosym(e)*s.I for e in row] for row in nn]);LL=s.Matrix([[tosym(e)*s.I for e in row] for row in ll]);QQ=s.Matrix([[tosym(e) for e in row] for row in qmat]);LOW=s.Matrix([[tosym(e) for e in row] for row in low]);print('BLOCKS_DONE',flush=True);pickle.dump((D,theta,z,pv,qv,NN,LL,QQ,LOW),open('work/cy0_248_alpha_Hzero_native.pkl','wb'))
for i in range(3):
 for j in range(i,3):
  f=s.factor(LOW[i,j]);print('LOW',i,j,s.count_ops(f),f if s.count_ops(f)<180 else 'large',flush=True)
