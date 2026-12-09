import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
D,small,rest,tr=pickle.load(open('work/cy0_245_twostar_minus_'+sys.argv[1]+'.pkl','rb'));lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;tag=sys.argv[1];q=s.symbols('q');qv=-(lam+1)**2/(64*lam**2);allowed=[lam,lam+1,u,2*lam+1,c];nums=[]
for e in rest:
 n=s.factor(e).as_numer_denom()[0];n=s.prod(f**k for f,k in s.factor_list(n)[1] if not isunit(f,allowed));p=s.Poly(n,u);assert all(m[0]%2==0 for m,co in p.terms());n=s.expand(sum(co*q**(m[0]//2) for m,co in p.terms()));
 if tag in ['01','10']:n=s.factor(n.subs(q,qv)).as_numer_denom()[0]
 if n!=0:nums.append(n)
print('NUMS',[(s.count_ops(n),s.factor(n) if s.count_ops(n)<100 else'large') for n in nums],flush=True);sat=s.symbols('sat');vs=sorted(set().union(*(e.free_symbols for e in nums))-{lam},key=str);G=s.groebner(nums+[sat*lam*(lam+1)*(2*lam+1)-1],sat,*vs,lam,domain=s.QQ,order='grevlex');print('GBLEN',len(G),flush=True)
for e in G:print('EQ',s.factor(e),flush=True)
pickle.dump((D,small,rest,tr,nums,G),open('work/cy0_245_twostar_minus_finish_'+tag+'.pkl','wb'))
