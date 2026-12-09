import sys,pickle,sympy as s
sys.path.insert(0,'code');D,theta,aa,w,nums=pickle.load(open('work/cy0_248_Fzero_reduced.pkl','rb'));lam,x,g,*_=D;polys=pickle.load(open('work/cy0_248_Fzero_gzero_Ktheta.pkl','rb'));G=s.groebner(polys,theta,lam,order='lex');es=[]
for e in nums:
 po=s.Poly(e.subs(g,0),aa,w);rr=sum(G.reduce(co)[1]*aa**m[0]*w**m[1] for m,co in po.terms());rr=s.factor(rr)
 if rr!=0 and rr not in es:es.append(rr)
print('REDUCED_OPS',[s.count_ops(e) for e in es],flush=True);sat=s.symbols('sat');GB=s.groebner(es+polys+[sat*aa*(4*aa+1)-1],sat,w,aa,theta,lam,order='grevlex');print('GB',list(GB),flush=True);pickle.dump((es,polys,list(GB)),open('work/cy0_248_Fzero_gzero_Kfinish.pkl','wb'))
