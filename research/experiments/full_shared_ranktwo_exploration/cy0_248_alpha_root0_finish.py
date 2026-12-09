import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,z,N,L,qc,low,LOW=pickle.load(open('work/cy0_248_alpha_polynomial.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D
es,polys,GG,pp=pickle.load(open('work/cy0_248_alpha_root0_reduce.pkl','rb'));den=lam*q+lam+1;cores=[core(e.subs(p,pp),[lam,lam+1,q-1,den,2*lam*z-1]) for e in es];sat=s.symbols('sat');GB=s.groebner(cores+[sat*lam*(lam+1)*(q-1)*den-1],sat,z,q,lam,order='grevlex');print('Z_NONROOT_GB',list(GB),flush=True)
sub={p:pp,z:1/(2*lam),g:0};NN=N.subs(sub,simultaneous=True).applyfunc(s.factor);LL=L.subs(sub,simultaneous=True).applyfunc(s.factor);QQ=sum((mat*g**mon[0]*z**mon[1] for mon,mat in qc.items()),s.zeros(3)).subs(sub,simultaneous=True).applyfunc(s.cancel);BB=s.Matrix.vstack(s.Matrix.hstack(M.subs(p,pp),LL),s.Matrix.hstack(NN,QQ)).applyfunc(s.factor)
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import POSITIONS
co=[BB[i,j] for i,j in POSITIONS]
print('SHARED',[(i,co[i]) for i in [1,3,4,6,7,10,12,13,16,17,18,19]],flush=True)
for rows in [(0,3,4),(1,3,5),(2,4,5)]:print('STAR',rows,s.factor(BB.extract(rows,rows).det()),flush=True)
print('FULLD', (C-BB.T*A.inv()*BB).applyfunc(s.cancel)==s.zeros(6),flush=True)
pickle.dump((sub,BB,co,list(GB)),open('work/cy0_248_alpha_root0_finish.pkl','wb'))
