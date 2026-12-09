import pickle,sympy as s
es,GB=pickle.load(open('work/cy0_248_Fzero_gzero_Rnonzero.pkl','rb'));lam,theta,sat=s.symbols('lam theta sat');K=500*lam**2+500*lam-91;out=[s.factor(s.rem(e,K,lam)) for e in GB if not e.has(sat)];GG=s.groebner(out+[K],theta,lam,order='lex',domain=s.QQ);print('K_THETA',list(GG),flush=True);pickle.dump(list(GG),open('work/cy0_248_Fzero_gzero_Ktheta.pkl','wb'))
