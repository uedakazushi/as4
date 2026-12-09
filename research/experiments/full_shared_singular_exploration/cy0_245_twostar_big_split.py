import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
DD,small,rest,tr,polys,gb=pickle.load(open('work/cy0_245_twostar_big_final_pre.pkl','rb'));D,sub,sub2,nums,hom,allowed,q=DD;lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;H=s.factor(s.gcd(polys[1],polys[2]));print('H',H,flush=True);tag=sys.argv[1];extra=[H] if tag=='zero' else [s.cancel(polys[1]/H),s.cancel(polys[2]/H)];sat=s.symbols('sat');G=s.groebner(polys+extra+[sat*lam*(lam+1)*t*(t+1)*c*(c-2*lam-1)-1],sat,c,t,lam,domain=s.QQ,order='grevlex');print('GBLEN',len(G),flush=True)
for e in G:print('GB',s.factor(e),flush=True)
pickle.dump((DD,small,rest,tr,polys,H,G),open('work/cy0_245_twostar_big_split_'+tag+'.pkl','wb'))
