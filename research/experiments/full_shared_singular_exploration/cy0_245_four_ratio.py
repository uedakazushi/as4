import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
tag=sys.argv[1];data,vv,es,tr,units=pickle.load(open('work/cy0_245_rankone_four_'+tag+'.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,ini,b0,e0,t0,un,Y,Z,W=data;y,z,t,q=s.symbols('y z t q');u=x[6];sub={Y:u*u*y,W:u*u*z,x[10]:u*t};nums=[]
for e in es:
 n=s.factor(s.cancel(e.subs(sub,simultaneous=True))).as_numer_denom()[0];fac=s.factor_list(n);n=s.prod(f**k for f,k in fac[1] if f not in [u,t,y,z,lam,lam+1]);p=s.Poly(n,u);assert all(m[0]%2==0 for m,c in p.terms());nums.append(s.expand(sum(c*q**(m[0]//2) for m,c in p.terms())))
small,rest,tr2=elimination(s.Matrix(nums),{},lam,extra_units=[t,y,z,z-t,q]);print('TRACE',tr2,flush=True);print('VARS',sorted(set().union(*(e.free_symbols for e in rest))-{lam},key=str),flush=True)
for e in sorted(rest,key=s.count_ops):print('EQ',s.count_ops(e),s.factor(e),flush=True)
pickle.dump((data,vv,es,sub,nums,small,rest,tr2,(y,z,t,q)),open('work/cy0_245_four_ratio_'+tag+'.pkl','wb'))
