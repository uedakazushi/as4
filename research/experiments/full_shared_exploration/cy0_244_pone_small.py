import sys,pickle
sys.path.insert(0,'code');import sympy as s
D0,rep,ker,amp,hsub,vv,red=pickle.load(open('work/cy0_244_pone_generic.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,p,q,r,h1,h2,h3,M,H,N,L,Q,delta,vals,es=D0;s0=amp[0];small=[s.factor(s.cancel(e/s0)).as_numer_denom()[0] for e in red[3:] if e];sat=s.symbols('sat');units=lam*(lam+1)*(q-1)*(r-1)*g*(8*g-lam)*(8*g-lam-1);print('SMALL',small,flush=True);G=s.groebner(small+[sat*units-1],sat,q,r,g,lam,domain=s.QQ);print('GB',list(G),flush=True);pickle.dump((D0,rep,ker,amp,hsub,vv,red,small,units,G),open('work/cy0_244_pone_small.pkl','wb'))
