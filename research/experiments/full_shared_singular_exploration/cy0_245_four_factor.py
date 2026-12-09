import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
D,pivot,cores=pickle.load(open('work/cy0_245_four_resultants.pkl','rb'));data,vv,es,sub,nums,small,rest,tr2,(y,z,t,q)=D;lam=data[0];short=sorted(cores,key=s.count_ops);F=s.factor(s.gcd(short[0],short[1]));P=s.cancel(short[0]/F);Q=s.cancel(short[1]/F);tag=sys.argv[1];print('F',F,'P',s.factor(P),'Q',s.factor(Q),flush=True)
more=[F] if tag=='zero' else [P,Q];units=[t,y,z,z-t]+([] if tag=='zero' else [F]);new,rest,tr=elimination(s.Matrix(cores+more),{},lam,extra_units=units);print('TRACE',tr,flush=True)
for e in sorted(rest,key=s.count_ops):print('EQ',s.count_ops(e),s.factor(e) if s.count_ops(e)<400 else'large',flush=True)
pickle.dump((D,pivot,cores,F,P,Q,new,rest,tr,units),open('work/cy0_245_four_factor_'+tag+'.pkl','wb'))
