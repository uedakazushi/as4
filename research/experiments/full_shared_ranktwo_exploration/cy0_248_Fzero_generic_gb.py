import pickle,sympy as s
D,theta,aa,w,nums=pickle.load(open('work/cy0_248_Fzero_reduced.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D
for gv in [0,None]:
 es=[s.factor(e.subs({lam:2,theta:3})) for e in nums]
 if gv is not None:es=[e.subs(g,gv) for e in es]
 vv=[g,aa,w] if gv is None else [aa,w];GB=s.groebner(es,*vv,order='grevlex');print('NUMERIC',gv,list(GB),flush=True)
print('GENERIC_G0_START',flush=True);GB=s.groebner([e.subs(g,0) for e in nums],w,aa,domain=s.QQ.frac_field(lam,theta),order='grevlex');print('GENERIC_G0',list(GB),flush=True);pickle.dump((list(GB),nums),open('work/cy0_248_Fzero_generic_g0.pkl','wb'))
