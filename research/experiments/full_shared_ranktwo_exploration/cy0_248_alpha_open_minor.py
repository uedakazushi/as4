import sys,pickle,sympy as s
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField
D,z,quad,es,mon,mat=pickle.load(open('work/cy0_248_alpha_open_matrix.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D
# Descending degree puts the constant equation last.
order=sorted(range(len(mon)),key=lambda i:(sum(mon[i]),mon[i]),reverse=True);K=FractionField([lam,p,q]);rows=[[K.from_sympy(mat[i,j]) for j in order] for i in range(mat.rows)];ld={str(v):v for v in [lam,p,q]};pivots=[]
def simp(poly):return s.factor(s.sympify(str(poly),locals=ld))
rank=0;det=K.one;ids=list(range(len(rows)));chosen=[]
for col in range(len(order)):
 inds=[i for i in range(rank,len(rows)) if rows[i][col]]
 if not inds:continue
 ii=min(inds,key=lambda i:len(str(rows[i][col].n))+len(str(rows[i][col].d)));rows[ii],rows[rank]=rows[rank],rows[ii];ids[ii],ids[rank]=ids[rank],ids[ii];chosen.append(ids[rank]);pivot=rows[rank][col];det=det*pivot;pn=simp(pivot.n);pd=simp(pivot.d);pivots.append((pn,pd));print('PIVOT',rank,mon[order[col]],s.count_ops(pn),pn if s.count_ops(pn)<200 else 'large',flush=True);rows[rank]=[a/pivot for a in rows[rank]]
 for i in range(rank+1,len(rows)):
  coeff=rows[i][col]
  if coeff:rows[i]=[a-coeff*b for a,b in zip(rows[i],rows[rank])]
 rank+=1
print('RANK',rank,'ROWS',chosen,flush=True);print('DETERMINANT',simp(det.n),simp(det.d),flush=True);pickle.dump((chosen,simp(det.n),simp(det.d)),open('work/cy0_248_alpha_open_minor.pkl','wb'));pickle.dump((order,pivots,[[str(v) for v in row] for row in rows]),open('work/cy0_248_alpha_open_rref.pkl','wb'))
