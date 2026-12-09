import sys,pickle
sys.path.insert(0,'code');import sympy as s
D=pickle.load(open('work/cy0_248_ranktwo_blocks.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D;z=s.symbols('z');av=s.I/2;beta=av*d*(8*g-lam);ss={h:0,z1:(beta+(p-1)*av*z)/(lam*(q-1)),z2:av*z,alpha:av};NN=N.subs(ss,simultaneous=True).applyfunc(s.cancel);LL=L.subs(ss,simultaneous=True).applyfunc(s.cancel);target=(C+g*J)[:3,3:]-NN.T*H.inv()*LL;assert (k.T*target).applyfunc(s.cancel)==s.zeros(1,3)
w=s.symbols('w0:3');row=s.Matrix([w]);XQ=s.Matrix.vstack(M[:2,:2].inv()*(target[:2,:]-s.ones(2,1)*row),row);QQ=H.T*XQ;constraints=s.Matrix([QQ[0,1]-QQ[1,0],QQ[0,2]+QQ[2,0],QQ[1,2]-QQ[2,1]]);mat=constraints.jacobian(w);const=constraints.subs(dict.fromkeys(w,0));print('Q_PIVOT_DET',s.factor(mat.det()),flush=True);ws=-(mat.inv()*const);Q0=QQ.subs(dict(zip(w,ws)),simultaneous=True).applyfunc(s.cancel);assert (M*H.T.inv()*Q0+NN.T*H.inv()*LL-(C+g*J)[:3,3:]).applyfunc(s.cancel)==s.zeros(3)
low=(LL.T*H.T.inv()*Q0+Q0.T*H.inv()*LL).applyfunc(s.factor)
for i in range(3):
 for j in range(i,3):print('LOW',i,j,s.count_ops(low[i,j]),low[i,j] if s.count_ops(low[i,j])<200 else'large',flush=True)
vals={x[0]:p,x[1]:1,x[2]:q,x[3]:1,x[4]:1,x[5]:(p+q-2)/d};vals.update(dict(zip([x[6],x[7],x[8],x[10],x[11],x[12],x[15],x[16],x[17]],list(NN))));vals.update(dict(zip([x[9],x[13],x[18],x[14],x[19],x[20]],[Q0[0,0],Q0[0,1],Q0[2,0],Q0[1,1],Q0[1,2],Q0[2,2]])));pickle.dump((D,z,NN,LL,Q0,low,vals),open('work/cy0_248_alpha_root.pkl','wb'))
