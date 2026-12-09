import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
DD=pickle.load(open('work/cy0_245_twostar_open_split_'+sys.argv[1]+'.pkl','rb'));D,sub,sub2,nums,hom,allowed,q=DD;lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;tag=sys.argv[1];small,rest,tr=elimination(s.Matrix(hom),{},lam,extra_units=allowed);print('TRACE',tr,flush=True)
for e in sorted(rest,key=s.count_ops):print('EQ',s.count_ops(e),s.factor(e) if s.count_ops(e)<200 else'large',flush=True)
pickle.dump((DD,small,rest,tr),open('work/cy0_245_twostar_open_split_finish_'+tag+'.pkl','wb'))
if tag!='big':
 sat=s.symbols('sat');units=lam*(lam+1)*V*t*(t+1)*(V+2*lam+1)*(V+lam if tag=='F' else 1);G=s.groebner([s.together(e).as_numer_denom()[0] for e in rest]+[sat*units-1],sat,V,t,lam,domain=s.QQ,order='grevlex');print('GBLEN',len(G),flush=True)
 for e in G:print('GB',s.factor(e),flush=True)
 pickle.dump(G,open('work/cy0_245_twostar_open_split_gb_'+tag+'.pkl','wb'))
