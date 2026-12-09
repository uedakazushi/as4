import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,z,N,L,qc,low,LOW=pickle.load(open('work/cy0_248_alpha_polynomial.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D
es,cs,mins,gcd=pickle.load(open('work/cy0_248_alpha_root_0.pkl','rb'));fac=lam*p*q+lam*p-2*lam+p-1;units=[lam,lam+1,p-1,q-1,p*q-1];polys=[core(s.cancel(e/fac),units) for e in mins if e!=0];sat=s.symbols('sat');print('NONZERO_FACTOR_GB_START',len(polys),[s.total_degree(e) for e in polys],flush=True);GG=s.groebner(polys+[sat*lam*(lam+1)*(p-1)*(q-1)*(p*q-1)-1],sat,p,q,lam,order='grevlex');print('NONZERO_FACTOR_GB',list(GG),flush=True)
# Keep linear factor as an equation and allow only already known units.
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
ss,rest,tr=elimination(s.Matrix(es+[fac]),{},lam,retain=[p,q,z],extra_units=[p-1,q-1,p*q-1]);print('FACTOR_ZERO',ss,[s.count_ops(e) for e in rest],flush=True)
pp=(2*lam+1)/(lam*q+lam+1)
for e in es:print('SUB',s.factor(e.subs(p,pp)),flush=True)
pickle.dump((es,polys,list(GG),pp),open('work/cy0_248_alpha_root0_reduce.pkl','wb'))
