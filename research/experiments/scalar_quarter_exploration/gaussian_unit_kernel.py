import sympy as s
from sympy.polys.matrices import DomainMatrix

def gaussian_unit_kernel(R,pars):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(R).convert_to(dom).to_list();columns=list(range(R.cols));steps=[]
 while mat and columns:
  m=len(mat);n=len(columns);rn=[sum(bool(v)for v in row)for row in mat];cn=[sum(bool(row[j])for row in mat)for j in range(n)]
  choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(m)for j in range(n)if mat[i][j]and mat[i][j].is_ground]
  if not choices:break
  _,i,j=min(choices);mat[0],mat[i]=mat[i],mat[0]
  for row in mat:row[0],row[j]=row[j],row[0]
  columns[0],columns[j]=columns[j],columns[0];pivot=mat[0][0];inv=dom.exquo(dom.one,pivot);top=mat[0];steps.append((columns[0],pivot,list(columns[1:]),list(top[1:])));mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,m)];columns=columns[1:]
 nonzero=[row for row in mat if any(row)];print('UNIT_KERNEL_REDUCTION',len(steps),'RESIDUAL',len(nonzero),len(columns),flush=True)
 if nonzero:N=DomainMatrix(nonzero,(len(nonzero),len(columns)),dom).nullspace().to_Matrix()
 else:N=s.eye(len(columns))
 rows=N.rows;ans=s.zeros(rows,R.cols)
 for j,col in enumerate(columns):ans[:,col]=N[:,j]
 for col,pivot,tailcols,values in reversed(steps):
  for i in range(rows):ans[i,col]=s.expand(-sum((dom.to_sympy(v)*ans[i,c]for c,v in zip(tailcols,values)if v),s.S.Zero)/dom.to_sympy(pivot))
 ans=s.Matrix.vstack(*[(ans.row(i)/s.gcd_list(list(ans.row(i)))).applyfunc(s.cancel)for i in range(rows)])
 assert(R*ans.T).applyfunc(s.expand)==s.zeros(R.rows,rows);return ans
