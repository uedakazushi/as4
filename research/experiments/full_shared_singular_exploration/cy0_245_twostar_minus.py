import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
D=pickle.load(open('work/cy0_245_twostar_ratio.pkl','rb'));lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;tag=sys.argv[1];sub={t:-1};sub.update({b:1} if tag[0]=='0' else {V:-2*lam-1});sub.update({W:1} if tag[1]=='0' else {c:2*lam+1});small,rest,tr=elimination(s.Matrix(new),sub,lam,extra_units=[u,V,c]);print('TRACE',tr,flush=True)
for e in sorted(rest,key=s.count_ops):print('EQ',s.count_ops(e),s.factor(e),flush=True)
pickle.dump((D,small,rest,tr),open('work/cy0_245_twostar_minus_'+tag+'.pkl','wb'))
