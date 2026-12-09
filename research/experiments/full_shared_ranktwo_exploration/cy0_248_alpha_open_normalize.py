import sys,pickle,sympy as s
sys.path.insert(0,'code');from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,z,quad,es,mon,mat=pickle.load(open('work/cy0_248_alpha_open_matrix.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D;units=[lam,lam+1,p-1,q-1,p*q-1]
for i in range(mat.rows):
 co=s.factor(s.polys.polytools.gcd_list(list(mat[i,:])));un=s.cancel(co/core(co,units));print('ROW',i,un,flush=True)
 for j in range(mat.cols):mat[i,j]=s.cancel(mat[i,j]/un)
for j in range(mat.cols):
 co=s.factor(s.polys.polytools.gcd_list(list(mat[:,j])));un=s.cancel(co/core(co,units));print('COL',j,un,flush=True)
 for i in range(mat.rows):mat[i,j]=s.cancel(mat[i,j]/un)
pickle.dump((D,z,quad,es,mon,mat),open('work/cy0_248_alpha_open_matrix_normalized.pkl','wb'))
