import pickle,sympy as s
D,z,N,L,qc,low,LOW=pickle.load(open('work/cy0_248_alpha_polynomial.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D
F=lam**2*p*(q-1)**2-2*lam*(p-1)*(q-1)+q*(p-1)**2
nums=[s.Poly(s.fraction(LOW[i,j]/s.I)[0],g,z).as_expr() for i in range(3) for j in range(i,3)]
for gv in [0,lam/8,(lam+1)/8]:
 es=[s.factor(e.subs(g,gv)) for e in nums];es=[e for e in es if e!=0];cs=s.Matrix([[s.Poly(e,z).nth(k) for k in range(3)] for e in es]);print('ROOT',gv,'rows',cs.rows,flush=True)
 import itertools
 mins=[]
 for rows in itertools.combinations(range(cs.rows),3):
  det=s.factor(cs[list(rows),:].det());mins.append(det);print('MINOR',rows,s.count_ops(det),det if s.count_ops(det)<100 else 'large',flush=True)
 gcd=s.factor(s.polys.polytools.terms_gcd(s.polys.polytools.gcd_list(mins)));print('GCD',gcd,flush=True)
 pickle.dump((es,cs,mins,gcd),open('work/cy0_248_alpha_root_'+str(gv).replace('/','_')+'.pkl','wb'))
quad=[s.cancel(LOW[0,0]/(s.I*(8*g-lam))),s.cancel(LOW[1,1]/(s.I*(8*g-lam-1))),s.cancel(LOW[2,2]/(s.I*g))];quad=[s.fraction(e)[0] for e in quad]
es=quad+[e*v for e in quad for v in [g,z]]+[s.fraction(LOW[i,j]/s.I)[0] for i,j in [(0,1),(0,2),(1,2)]]
mon=[(a,b) for a in range(4) for b in range(4-a)];mat=s.Matrix([[s.Poly(e,g,z).coeff_monomial(g**a*z**b) for a,b in mon] for e in es]);print('OPEN MATRIX',mat.shape,flush=True)
pickle.dump((D,z,quad,es,mon,mat),open('work/cy0_248_alpha_open_matrix.pkl','wb'))
