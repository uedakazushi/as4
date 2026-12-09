import sys,pickle
sys.path.insert(0,'code');import sympy as s
D=pickle.load(open('work/cy0_248_ranktwo_blocks.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D
hv=s.solve(eq[0],h)[0];ee=[s.factor(s.cancel(e.subs(h,hv))) for e in eq[1:]];print('H',s.factor(hv),flush=True)
for e in ee:print('REDUCED',e,flush=True)
print('LEFT_KERNEL',MM.T.nullspace(),flush=True)
pickle.dump((D,hv,ee),open('work/cy0_248_ranktwo_consistency.pkl','wb'))
