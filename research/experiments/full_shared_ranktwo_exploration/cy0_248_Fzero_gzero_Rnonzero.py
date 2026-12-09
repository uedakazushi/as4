import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
mat,mon,co,polys,GB0=pickle.load(open('work/cy0_248_Fzero_gzero_minors.pkl','rb'));lam,theta,sat=s.symbols('lam theta sat');R=theta+2*lam**2+lam;units=[lam,lam+1,theta,theta-lam,lam**2+theta,R];es=[core(p,units) for p in polys];print('CORE_OPS',[s.count_ops(e) for e in es],flush=True);GB=s.groebner(es+[sat*s.prod(units)-1],sat,theta,lam,order='grevlex');print('GB_LENGTH',len(GB),'DIM0',GB.is_zero_dimensional,flush=True)
if GB.is_zero_dimensional:GB=GB.fglm('lex')
for e in GB:print('GB',s.factor(e),flush=True)
pickle.dump((es,list(GB)),open('work/cy0_248_Fzero_gzero_Rnonzero.pkl','wb'))
