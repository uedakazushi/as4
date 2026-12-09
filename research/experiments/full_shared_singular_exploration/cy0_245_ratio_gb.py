import sys,pickle,time
sys.path.insert(0,'code');import sympy as s
lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=pickle.load(open('work/cy0_245_twostar_ratio.pkl','rb'));z=s.symbols('z');nums=[]
for e in new:
 n=s.together(e).as_numer_denom()[0];fac=s.factor_list(n);n=s.prod(f**k for f,k in fac[1] if f not in [u,t,lam,lam+1]);assert all(mon[0]%2==0 for mon,co in s.Poly(n,u).terms());n=s.Poly(n,u);nums.append(s.expand(sum(co*z**(mon[0]//2) for mon,co in n.terms())))
hom=[n for n in nums if not n.has(z)];lin=[n for n in nums if n.has(z)];print('COUNTS',len(hom),len(lin),flush=True);assert len(lin)==2;hom.append(s.resultant(*lin,z));
if sys.argv[1]=='special':hom=[n.subs(lam,2) for n in hom];K=s.QQ
else:K=s.QQ.frac_field(lam)
print('START',flush=True);G=s.groebner(hom,b,c,V,W,t,order='grevlex',domain=K);print('GBLEN',len(G),flush=True)
for e in G:print('EQ',s.factor(e),flush=True)
pickle.dump((lam,(t,V,W,b,c),hom,G,lin),open('work/cy0_245_ratio_gb_'+sys.argv[1]+'.pkl','wb'))
