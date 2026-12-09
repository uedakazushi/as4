import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
DD=pickle.load(open('work/cy0_245_four_factor_zero.pkl','rb'));D,pivot,cores,F,P,Q,new,rest,tr,units=DD;data,vv,es,sub,nums,small,rest0,tr2,(y,z,t,q)=D;lam=data[0];tag=sys.argv[1]
ss={'A':{z:2*lam*t/(lam-1)},'B':{t:lam**2/(lam**2-1)},'D':{t:lam**2*(lam-1)/(lam+1)**3}}[tag];v2,eqs,tr2=elimination(s.Matrix(rest),ss,lam,extra_units=[lam-1,z,t,(lam+1)**2*t+lam**2]);print('TRACE',tr2,flush=True)
for e in sorted(eqs,key=s.count_ops):print('EQ',s.count_ops(e),s.factor(e),flush=True)
pickle.dump((DD,v2,eqs,tr2),open('work/cy0_245_four_Fzero_'+tag+'.pkl','wb'))
