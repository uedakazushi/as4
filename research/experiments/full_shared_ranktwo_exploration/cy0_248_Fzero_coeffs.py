import sys,pickle,sympy as s
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField
D,beta,ss,ee,mat,sol,left=pickle.load(open('work/cy0_248_ranktwo_generic.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D;theta,z=s.symbols('theta z');pv=theta*(2*lam+1-theta)/(lam**2+theta);qv=lam*((lam+2)*theta-lam)/(theta*(lam**2+theta));spq={p:pv,q:qv};hv=s.factor(sol[h].subs(spq,simultaneous=True));bv=s.factor(sol[beta].subs(spq,simultaneous=True));print('H',hv,flush=True);print('BETA_OPS',s.count_ops(bv),flush=True)
sub={p:pv,q:qv,h:hv,z1:(bv+(pv-1)*alpha*z)/(lam*(qv-1)),z2:alpha*z};NN=N.subs(sub,simultaneous=True).applyfunc(s.cancel);LL=L.subs(sub,simultaneous=True).applyfunc(s.cancel);print('NL',sum(s.count_ops(e) for e in NN),sum(s.count_ops(e) for e in LL),flush=True)
def coeffs(mat):
 out={}
 for ii in range(mat.rows):
  for jj in range(mat.cols):
   for mon,co in s.Poly(s.expand(mat[ii,jj]),g,z).terms():
    if mon not in out:out[mon]=s.zeros(mat.rows,mat.cols)
    out[mon][ii,jj]=s.cancel(co)
 return out
nc=coeffs(NN);lc=coeffs(LL);target=coeffs((C+g*J)[:3,3:]);
for m1,N1 in nc.items():
 for m2,L1 in lc.items():
  mon=tuple(a+b for a,b in zip(m1,m2));target[mon]=target.get(mon,s.zeros(3))-N1.T*H.inv()*L1
qc={};dp=s.factor((pv*qv-1));mp=M.subs(spq,simultaneous=True).applyfunc(s.cancel);kp=k.subs(spq,simultaneous=True).applyfunc(s.cancel)
for mon,T in sorted(target.items()):
 T=T.applyfunc(s.cancel);assert (kp.T*T).applyfunc(s.cancel)==s.zeros(1,3)
 w0=((lam+1)*dp*(qv*T[0,1]-T[1,1]+lam*T[0,2]-lam*pv*T[1,2])/lam-(qv-1)*(T[0,0]-pv*T[1,0])+(pv-1)*(qv*T[0,0]-T[1,0]))/(2*(pv-1)*(qv-1))
 w1=lam*(T[0,0]-pv*T[1,0]+(pv-1)*w0)/((lam+1)*dp);w2=(-(qv-1)*w0+qv*T[0,0]-T[1,0])/((lam+1)*dp);ww=s.Matrix([[w0,w1,w2]]);XQ=s.Matrix.vstack(mp[:2,:2].inv()*(T[:2,:]-s.ones(2,1)*ww),ww);QQ=(H.T*XQ).applyfunc(s.cancel)
 assert s.cancel(QQ[0,1]-QQ[1,0])==s.cancel(QQ[0,2]+QQ[2,0])==s.cancel(QQ[1,2]-QQ[2,1])==0;assert (mp*H.T.inv()*QQ-T).applyfunc(s.cancel)==s.zeros(3);qc[mon]=QQ;print('Q_COEFFICIENT',mon,'OPS',sum(s.count_ops(e) for e in QQ),flush=True)
pickle.dump((D,theta,z,pv,qv,NN,LL,nc,lc,qc),open('work/cy0_248_Fzero_coeffs.pkl','wb'))
