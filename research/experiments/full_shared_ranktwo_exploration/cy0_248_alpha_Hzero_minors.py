import sys,pickle,sympy as s,itertools
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
lam,theta,z=s.symbols('lam theta z');sat=s.symbols('sat');baseunits=[lam,lam+1,theta,theta-lam,lam**2*(lam+2)-(2*lam+1)*theta,lam**2+2*lam+(2*lam+1)*theta,lam-1,2*lam+1]
for tag in ['plus','minus','middle','linear']:
 gv,es,gcd=pickle.load(open('work/cy0_248_alpha_Hzero_gbranch_'+tag+'.pkl','rb'));units=baseunits+([lam+2] if tag in ['minus','linear'] else [])+([lam**2+2*lam*theta+2*lam+theta] if tag=='linear' else []);cs=s.Matrix([[s.Poly(e,z).nth(k) for k in range(3)] for e in es]);polys=[]
 for rows in itertools.combinations(range(cs.rows),3):
  f=core(cs[list(rows),:].det(),units)
  if f!=0 and f not in polys:polys.append(f)
 print('BRANCH',tag,'MINORS',len(polys),'GCD',s.factor(s.polys.polytools.gcd_list(polys)),flush=True);pickle.dump((gv,es,units,polys),open('work/cy0_248_alpha_Hzero_minors_'+tag+'.pkl','wb'));GG=s.groebner(polys+[sat*s.prod(units)-1],sat,theta,lam,order='grevlex');print('GB',tag,'LEN',len(GG),'DIM0',GG.is_zero_dimensional,flush=True)
 if GG.is_zero_dimensional:GG=GG.fglm('lex')
 for e in GG:print('BASIS',tag,s.factor(e),flush=True)
 pickle.dump((gv,es,units,polys,list(GG)),open('work/cy0_248_alpha_Hzero_gb_'+tag+'.pkl','wb'))
