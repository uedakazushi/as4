import sys,pickle,sympy as s,itertools
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,z,pv,qv,N,L,Q,LOW=pickle.load(open('work/cy0_248_alpha_Hzero_native.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D;den=lam**2*(lam+2)-(2*lam+1)*theta;d1=lam**2+2*lam+(2*lam+1)*theta;units=[lam,lam+1,theta,theta-lam,den,d1,g,8*g-lam,8*g-lam-1];quad=[core(LOW[i,i],units) for i in range(3)];print('QUAD_DEGREES',[(s.degree(e,g),s.degree(e,z)) for e in quad],flush=True)
res=[]
for i,j in itertools.combinations(range(3),2):
 rr=core(s.resultant(quad[i],quad[j],z),units);res.append(rr);ff=s.factor_list(rr)[1];print('RESULTANT',i,j,[(f if s.count_ops(f)<80 else str(s.count_ops(f))+'ops',e) for f,e in ff],flush=True)
pickle.dump((D,theta,z,units,quad,res),open('work/cy0_248_alpha_Hzero_resultants.pkl','wb'))
