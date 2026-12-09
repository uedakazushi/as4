import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
D=pickle.load(open('work/cy0_245_twostar_ratio.pkl','rb'));lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;bs=2*lam+1;bv=(V*t*(lam+2)+V*(lam+1)+lam*t-lam-1)/(t*(V+bs));wv=(c*(lam*t+lam-1)-lam*t+lam+1)/(bs-c);sub={b:bv,W:wv};allowed=[lam,lam+1,u,t,V,c,t+1,V+bs,c-bs];q=s.symbols('q');nums=[]
for e in new:
 n=s.factor(s.cancel(e.subs(sub,simultaneous=True))).as_numer_denom()[0];
 if n==0:continue
 n=s.prod(f**k for f,k in s.factor_list(n)[1] if not isunit(f,allowed));p=s.Poly(n,u);assert all(m[0]%2==0 for m,c0 in p.terms());nums.append(s.expand(sum(c0*q**(m[0]//2) for m,c0 in p.terms())))
for n in sorted(nums,key=s.count_ops):print('EQ',s.count_ops(n),s.factor(n) if s.count_ops(n)<200 else'large',flush=True)
pickle.dump((D,sub,nums,allowed,q),open('work/cy0_245_twostar_open.pkl','wb'))
