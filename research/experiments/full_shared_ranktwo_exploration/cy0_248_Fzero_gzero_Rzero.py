import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,aa,w,nums=pickle.load(open('work/cy0_248_Fzero_reduced.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D
ss={g:0,theta:-lam*(2*lam+1)};es=[core(e.subs(ss,simultaneous=True),[lam,lam+1,2*lam+1,aa]) for e in nums if e.subs(ss,simultaneous=True)!=0]
for e in es:print('EQ',s.factor(e),flush=True)
sat=s.symbols('sat');GB=s.groebner(es+[sat*lam*(lam+1)*(2*lam+1)*aa-1],sat,w,aa,lam,order='grevlex');print('GB',list(GB),flush=True);pickle.dump((ss,es,list(GB)),open('work/cy0_248_Fzero_gzero_Rzero.pkl','wb'))
