import pickle,sympy as s
D,z,N,L,qc,low,LOW=pickle.load(open('work/cy0_248_alpha_polynomial.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,NN,LL,v,eq,MM=D
Q=sum((mat*g**mon[0]*z**mon[1] for mon,mat in qc.items()),s.zeros(3));BB=s.Matrix.vstack(s.Matrix.hstack(M,L),s.Matrix.hstack(N,Q));ss={lam:2,p:2,q:3};bs=BB.subs(ss).applyfunc(s.cancel)
print('NUMERIC LOW',LOW.subs(ss).applyfunc(s.factor),flush=True)
for rows in [(0,3,4),(1,3,5),(2,4,5)]:print('NUMERIC STAR',rows,s.factor(bs.extract(rows,rows).det()),flush=True)
stars=[]
for rows in [(0,3,4),(1,3,5),(2,4,5)]:
 mat=BB.extract(rows,rows);e=s.cancel(mat.det(method='domain-ge'));f=s.factor(e);stars.append(f);print('STAR',rows,s.count_ops(f),f if s.count_ops(f)<250 else 'large',flush=True)
pickle.dump((D,z,N,L,Q,LOW,BB,stars),open('work/cy0_248_alpha_stars.pkl','wb'))
