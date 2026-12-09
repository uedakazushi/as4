import sys,pickle
sys.path.insert(0,'code');import sympy as s
DD=pickle.load(open('work/cy0_245_four_factor_zero.pkl','rb'));D,pivot,cores,F,P,Q,new,rest,tr,units=DD;data,vv,es,sub,nums,small,rest0,tr2,(y,z,t,q)=D;lam,x,g,U,Km,A,B,C,J,DF,R,ini,b0,e0,t0,un,Y,Z,W=data;u=x[6];tag=sys.argv[1]
ss={'A':{t:lam**2*(lam-1)/((lam+1)*(lam**2+1)),z:2*lam**3/((lam+1)*(lam**2+1))},'D':{t:lam**2*(lam-1)/(lam+1)**3,z:lam**2/(lam+1)**2}}[tag];ss[y]=s.factor(new[y].subs(ss,simultaneous=True));pp=s.factor(pivot.subs(ss,simultaneous=True));print('PIVOT_IMAGE',pp,flush=True);sol=s.solve(pp,q);
if not sol:raise SystemExit('NO_AMPLITUDE_SOLUTION')
qv=s.factor(sol[0]);print('RATIOS',ss,'U2',qv,flush=True);v1={k:s.factor(s.cancel(v.subs(sub,simultaneous=True).subs(ss,simultaneous=True))) for k,v in {**{v:v for v in [g,*x]},**vv}.items()};v1[u]=u
amp=u*u-qv;G=s.groebner([amp],u,domain=s.QQ.frac_field(lam));reduce=lambda v:s.factor(G.reduce(s.together(v).as_numer_denom()[0])[1]);res=[reduce(e.subs(v1,simultaneous=True)) for e in DF];print('RESIDUAL',set(res),flush=True);print('SHARED',[(i,reduce(v1.get(x[i],x[i]))) for i in [6,7,10,12,13,16,17,18,19]],flush=True)
for k,v in v1.items():print(k,s.factor(v),flush=True)
pickle.dump((data,v1,qv,ss),open('work/cy0_245_four_candidate_'+tag+'.pkl','wb'))
