import sys,pickle
sys.path.insert(0,'code');import sympy as s
DD,p,sol,eq,H2=pickle.load(open('work/cy0_245_twostar_G_final.pkl','rb'));D,sub,sub2,nums,hom,allowed,q=DD;lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;ss2={**sol,c:-sol[V]};ss2.update({k:s.cancel(v.subs(ss2,simultaneous=True)) for k,v in sub.items()});v0={**{k:k for k in [g,*x]},**base};v1={k:s.cancel(v.subs(ss,simultaneous=True).subs(ss2,simultaneous=True)) for k,v in v0.items()};from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
ll,xx,gg,U,Km,A,B,C,J,DF,R=setup();G=s.groebner([p,u*u-s.Rational(1,32)],u,lam,domain=s.QQ);red=lambda e:s.factor(G.reduce(s.together(e).as_numer_denom()[0])[1]);print('BAD_DENOMS',[(str(k),s.resultant(s.together(v).as_numer_denom()[1],p,lam)==0) for k,v in v1.items() if s.together(v).as_numer_denom()[1].has(lam)],flush=True)
print('FULL_D',set(red(e.subs(v1,simultaneous=True)) for e in DF),flush=True)
print('SHARED',[(i,red(v1[x[i]])) for i in [1,3,4,6,7,10,12,13,16,17,18,19]],flush=True)
BB=B.subs(v1,simultaneous=True)
for I in [[0,1,2],[0,3,4],[1,3,5],[2,4,5]]:print('STAR',I,red(BB[I,I].det()),flush=True)
pickle.dump((D,p,sol,v1),open('work/cy0_245_twostar_G_check.pkl','wb'))
