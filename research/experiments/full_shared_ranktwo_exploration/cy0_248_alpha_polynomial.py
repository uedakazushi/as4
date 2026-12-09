import sys,pickle
sys.path.insert(0,'code');import sympy as s
D=pickle.load(open('work/cy0_248_ranktwo_blocks.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D;z=s.symbols('z');av=s.I/2;beta=av*d*(8*g-lam);ss={h:0,z1:(beta+(p-1)*av*z)/(lam*(q-1)),z2:av*z,alpha:av};NN=N.subs(ss,simultaneous=True).applyfunc(s.cancel);LL=L.subs(ss,simultaneous=True).applyfunc(s.cancel)
def coeffs(mat):
 out={}
 for ii in range(mat.rows):
  for jj in range(mat.cols):
   po=s.Poly(s.expand(mat[ii,jj]),g,z)
   for mon,co in po.terms():
    if mon not in out:out[mon]=s.zeros(mat.rows,mat.cols)
    out[mon][ii,jj]=s.cancel(co)
 return out
nc=coeffs(NN);lc=coeffs(LL);target=coeffs((C+g*J)[:3,3:]);
for m1,N1 in nc.items():
 for m2,L1 in lc.items():
  mon=tuple(a+b for a,b in zip(m1,m2));target[mon]=target.get(mon,s.zeros(3))-N1.T*H.inv()*L1
qc={}
for mon,T in sorted(target.items()):
 T=T.applyfunc(s.cancel);assert (k.T*T).applyfunc(s.cancel)==s.zeros(1,3)
 w0=((lam+1)*d*(q*T[0,1]-T[1,1]+lam*T[0,2]-lam*p*T[1,2])/lam-(q-1)*(T[0,0]-p*T[1,0])+(p-1)*(q*T[0,0]-T[1,0]))/(2*(p-1)*(q-1))
 w1=lam*(T[0,0]-p*T[1,0]+(p-1)*w0)/((lam+1)*d);w2=(-(q-1)*w0+q*T[0,0]-T[1,0])/((lam+1)*d);ww=s.Matrix([[w0,w1,w2]]);XQ=s.Matrix.vstack(M[:2,:2].inv()*(T[:2,:]-s.ones(2,1)*ww),ww);QQ=(H.T*XQ).applyfunc(s.cancel)
 assert s.cancel(QQ[0,1]-QQ[1,0])==s.cancel(QQ[0,2]+QQ[2,0])==s.cancel(QQ[1,2]-QQ[2,1])==0;assert (M*H.T.inv()*QQ-T).applyfunc(s.cancel)==s.zeros(3);qc[mon]=QQ;print('Q_COEFFICIENT',mon,'OPS',sum(s.count_ops(e) for e in QQ),flush=True)
low={}
for m1,L1 in lc.items():
 for m2,Q1 in qc.items():
  mon=tuple(a+b for a,b in zip(m1,m2));low[mon]=low.get(mon,s.zeros(3))+L1.T*H.T.inv()*Q1+Q1.T*H.inv()*L1
for mon,MM0 in low.items():low[mon]=MM0.applyfunc(s.factor);print('LOW_COEFFICIENT',mon,'OPS',sum(s.count_ops(e) for e in low[mon]),flush=True)
LOW=sum((mat*g**mon[0]*z**mon[1] for mon,mat in low.items()),s.zeros(3)).applyfunc(s.factor)
for i in range(3):
 for j in range(i,3):print('LOW',i,j,s.count_ops(LOW[i,j]),LOW[i,j] if s.count_ops(LOW[i,j])<250 else'large',flush=True)
pickle.dump((D,z,NN,LL,qc,low,LOW),open('work/cy0_248_alpha_polynomial.pkl','wb'))
