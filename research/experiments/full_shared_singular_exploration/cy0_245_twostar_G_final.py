import sys,pickle
sys.path.insert(0,'code');import sympy as s
DD=pickle.load(open('work/cy0_245_twostar_open_split_G.pkl','rb'));D,sub,sub2,nums,hom,allowed,q=DD;lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=D;G=pickle.load(open('work/cy0_245_twostar_open_split_lex_G.pkl','rb'));sat=G.gens[0];p=2*lam**4+4*lam**3+6*lam**2+4*lam+1;H=s.groebner(list(G)+[p],sat,V,t,lam,domain=s.QQ);print('RADICAL',list(H),flush=True);sol=s.solve([e for e in H if e.has(V,t)],[V,t],dict=True)[0];print('SOL',sol,flush=True);K=s.groebner([p],lam,domain=s.QQ.poly_ring(q));eq=[]
for n in nums:
 val=s.factor(n.subs(sol,simultaneous=True));rr=s.factor(K.reduce(s.together(val).as_numer_denom()[0])[1]);print('EQ',rr,flush=True);eq.append(rr)
H2=s.groebner(eq+[p],q,lam,domain=s.QQ);print('FINAL',list(H2),flush=True);pickle.dump((DD,p,sol,eq,H2),open('work/cy0_245_twostar_G_final.pkl','wb'))
