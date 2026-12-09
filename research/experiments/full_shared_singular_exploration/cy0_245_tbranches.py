import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=pickle.load(open('work/cy0_245_twostar_ratio.pkl','rb'));tag=sys.argv[1];tv={'minusone':-1,'high':(lam+1)/lam,'low':lam/(lam+1)}[tag];small,rest,tr=elimination(s.Matrix(new),{t:tv},lam,extra_units=[u]);print('TRACE',[e['variable'] for e in tr],flush=True);print('VALUES',small,flush=True)
for e in sorted(rest,key=s.count_ops):print('EQ',s.factor(e),flush=True)
pickle.dump((lam,x,g,base,ss,new,small,rest,tr,(u,t,V,W,b,c)),open('work/cy0_245_tbranch_'+tag+'.pkl','wb'))
