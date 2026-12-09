import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
D,sub,nums,allowed,q=pickle.load(open('work/cy0_245_twostar_open.pkl','rb'));lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;hom=[n for n in nums if not n.has(q)];lin=[n for n in nums if n.has(q)];print('COUNTS',len(hom),len(lin),flush=True);rr=s.factor(s.resultant(*lin,q));rr=s.prod(f**k for f,k in s.factor_list(rr)[1] if not isunit(f,allowed));hom.append(s.expand(rr));sat=s.symbols('sat');
G=s.groebner(hom+[sat*lam*(lam+1)*t*(t+1)*V*c*(V+2*lam+1)*(c-2*lam-1)-1],sat,V,c,t,domain=s.QQ.frac_field(lam),order='grevlex');print('GBLEN',len(G),flush=True)
for e in G:print('EQ',s.factor(e),flush=True)
pickle.dump((D,sub,nums,hom,G),open('work/cy0_245_twostar_open_gb_generic.pkl','wb'))
