import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,z,pv,qv,N,L,Q,LOW=pickle.load(open('work/cy0_248_Fzero_native.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D;aa,w=s.symbols('aa w');nums=[]
for i in range(3):
 for j in range(i,3):
  ex=s.cancel((LOW[i,j]*alpha**3).subs(z,w/alpha**2));num,den=ex.as_numer_denom();po=s.Poly(num,alpha);assert all(e[0]%2==0 for e,c in po.terms());f=sum(c*aa**(e[0]//2) for e,c in po.terms());f=core(f,[lam,lam+1,theta,theta-lam,lam**2+theta,aa]);nums.append(f);print('NUM',i,j,s.count_ops(f),s.degree(f,g),s.degree(f,aa),s.degree(f,w),flush=True)
pickle.dump((D,theta,aa,w,nums),open('work/cy0_248_Fzero_reduced.pkl','wb'));polys=[core(e.subs(g,0),[lam,lam+1,theta,theta-lam,lam**2+theta,aa]) for e in nums if e.subs(g,0)!=0];print('GZERO_FACTORS',[s.factor(e) if s.count_ops(e)<100 else str(s.count_ops(e))+'ops' for e in polys],flush=True);sat=s.symbols('sat');print('GZERO_GB_START',flush=True);GB=s.groebner(polys+[sat*lam*(lam+1)*theta*(theta-lam)*(lam**2+theta)*aa-1],sat,w,aa,theta,lam,order='grevlex');print('GZERO_GB',list(GB),flush=True);pickle.dump((polys,list(GB)),open('work/cy0_248_Fzero_gzero_gb.pkl','wb'))
