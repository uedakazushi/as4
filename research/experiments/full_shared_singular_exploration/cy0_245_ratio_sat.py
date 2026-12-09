import sys,pickle
sys.path.insert(0,'code');import sympy as s
lam,x,g,base,es,ss,new,(u,t,V,W,b,c)=pickle.load(open('work/cy0_245_twostar_ratio.pkl','rb'));z,h=s.symbols('z h');nums=[]
for e in new:
 n=s.together(e).as_numer_denom()[0];n=s.prod(f**k for f,k in s.factor_list(n)[1] if f not in [u,t,lam,lam+1]);p=s.Poly(n,u);nums.append(s.expand(sum(co*z**(mon[0]//2) for mon,co in p.terms())))
hom=[n for n in nums if not n.has(z)];lin=[n for n in nums if n.has(z)];hom.append(s.resultant(*lin,z));tag=sys.argv[1]
if tag=='generic':K=s.QQ.frac_field(lam);gens=[h,b,c,V,W,t];sat=h*t*V*c-1
else:K=s.QQ;gens=[h,b,c,V,W,t,lam];sat=h*lam*(lam+1)*t*V*c-1
print('START',tag,flush=True);G=s.groebner(hom+[sat],*gens,domain=K,order='grevlex');print('GBLEN',len(G),flush=True)
for e in G:print('EQ',s.factor(e),flush=True)
pickle.dump(G,open('work/cy0_245_ratio_sat_'+tag+'.pkl','wb'))
