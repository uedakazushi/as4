import sys,pickle,itertools
sys.path.insert(0,'code');import sympy as s
D0,MM,mins,G=pickle.load(open('work/cy0_243_low_minors.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,p,q,r,h1,h2,h3,M,H,N,L,Q,delta,vals,es=D0;M0=MM.subs(g,0).applyfunc(s.factor);polys=[]
for rows in itertools.combinations(range(6),3):
 e=s.factor(M0[list(rows),:].det())
 if not e:continue
 factors=s.factor_list(e)[1];core=s.S.One
 for f,k in factors:
  if any(not s.cancel(f/unit).free_symbols for unit in [lam,lam+1,delta]):continue
  core*=f**k
 core=s.factor(core);polys.append(core);print('MINOR',rows,s.count_ops(core),core,flush=True)
sat=s.symbols('sat');print('GB_BEGIN',flush=True);G=s.groebner(polys+[sat*lam*(lam+1)*delta-1],sat,p,q,r,lam,domain=s.QQ);print('GB',list(G),flush=True);pickle.dump((D0,MM,M0,polys,G),open('work/cy0_244_gzero.pkl','wb'))
