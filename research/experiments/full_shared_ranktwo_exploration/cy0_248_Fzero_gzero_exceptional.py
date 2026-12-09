import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,aa,w,nums=pickle.load(open('work/cy0_248_Fzero_reduced.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D;sat=s.symbols('sat');es=[e.subs(g,0) for e in nums if e.subs(g,0)!=0];units=[lam,lam+1,theta,theta-lam,lam**2+theta,aa,4*aa+1]
for tag,lv in [('one',1),('minus_two',-2),('quadratic',None)]:
 if lv is None:polys=es+[500*lam**2+500*lam-91];un=s.prod(units);vv=[sat,w,aa,theta,lam]
 else:polys=[e.subs(lam,lv) for e in es];un=s.prod(units).subs(lam,lv);vv=[sat,w,aa,theta]
 print('START',tag,flush=True);GB=s.groebner(polys+[sat*un-1],*vv,order='grevlex');print('GB',tag,list(GB),flush=True);pickle.dump(list(GB),open('work/cy0_248_Fzero_gzero_exceptional_'+tag+'.pkl','wb'))
