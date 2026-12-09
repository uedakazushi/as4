import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
D=pickle.load(open('work/cy0_248_ranktwo_blocks.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D
ee=eq.subs(p,1).applyfunc(s.factor)
print('BOUNDARY_EQ',ee,flush=True)
ss,rest,tr=elimination(ee,{},lam,retain=[q,alpha,z1,z2],extra_units=[alpha,q-1]);print('SOL',ss,'REST',rest,flush=True)
pickle.dump((D,ee,ss,rest,tr),open('work/cy0_248_ranktwo_boundary.pkl','wb'))
