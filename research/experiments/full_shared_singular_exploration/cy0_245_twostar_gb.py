import sys,pickle,time
sys.path.insert(0,'code');import sympy as s
*_,base,es,tr,units=pickle.load(open('work/cy0_245_twostar.pkl','rb'));lam=s.symbols('lam');vs=sorted(set().union(*(e.free_symbols for e in es))-{lam},key=str);print('VARS',vs,flush=True)
nums=[s.together(e).as_numer_denom()[0] for e in es];G=s.groebner(nums,*vs,order='grevlex',domain=s.QQ.frac_field(lam));print('GB',len(G),flush=True)
for e in G: print('EQ',s.factor(e),flush=True)
pickle.dump(G,open('work/cy0_245_twostar_gb.pkl','wb'))
