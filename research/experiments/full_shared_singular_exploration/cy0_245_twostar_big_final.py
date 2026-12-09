import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
DD,small,rest,tr=pickle.load(open('work/cy0_245_twostar_open_split_finish_big.pkl','rb'));D,sub,sub2,nums,hom,allowed,q=DD;lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;F=V*c-(lam+1)*V+lam*c;G=V+c;f=s.factor(F.subs(small,simultaneous=True));g0=s.factor(G.subs(small,simultaneous=True));print('IMAGES',f,g0,flush=True);units=[lam,lam+1,t,t+1,c,c-2*lam-1,f,g0];polys=[]
for e in rest:
 n=s.together(e).as_numer_denom()[0];p=s.prod(a**k for a,k in s.factor_list(n)[1] if not isunit(a,units));polys.append(s.expand(p));print('CORE',s.count_ops(p),s.factor(p) if s.count_ops(p)<250 else'large',flush=True)
sat=s.symbols('sat');gb=s.groebner(polys+[sat*lam*(lam+1)*t*(t+1)*c*(c-2*lam-1)-1],sat,c,t,lam,domain=s.QQ,order='grevlex');print('GBLEN',len(gb),flush=True)
for e in gb:print('GB',s.factor(e),flush=True)
pickle.dump((DD,small,rest,tr,polys,gb),open('work/cy0_245_twostar_big_final.pkl','wb'))
