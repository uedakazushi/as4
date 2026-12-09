import sys,pickle
sys.path.insert(0,'code');import sympy as s
DD=pickle.load(open('work/cy0_245_four_factor_nonzero.pkl','rb'));D,pivot,cores,F,P,Q,new,rest,tr,units=DD;data,vv,es,sub,nums,small,rest0,tr2,(y,z,t,q)=D;lam=data[0];fi=s.factor(F.subs(new,simultaneous=True));fs=[f for f,k in s.factor_list(fi.as_numer_denom()[0])[1]];allowed=[lam,lam+1,y]+fs;from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
clean=[]
for e in rest:
 c=s.prod(f**k for f,k in s.factor_list(s.together(e).as_numer_denom()[0])[1] if not isunit(f,allowed));clean.append(s.expand(c))
print('CLEAN',[(s.count_ops(e),s.degree(e,y),s.degree(e,t)) for e in clean],flush=True);sat=s.symbols('sat');G=s.groebner(clean+[sat*lam*(lam+1)*y-1],sat,y,t,lam,domain=s.QQ,order='grevlex');print('GBLEN',len(G),flush=True)
for e in G:print('EQ',s.factor(e),flush=True)
pickle.dump((DD,clean,G),open('work/cy0_245_four_nonzero_gb.pkl','wb'))
