import sympy as s
from sympy.polys.matrices import DomainMatrix

def rect_minor(M,pars,point,rank):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(M).convert_to(dom).to_list();rows=list(range(M.rows));cols=list(range(M.cols));chosenr=[];chosenc=[];steps=0
 while len(chosenr)<rank:
  m=len(mat);n=len(mat[0]);rn=[sum(bool(v)for v in row)for row in mat];cn=[sum(bool(row[j])for row in mat)for j in range(n)]
  choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(m)for j in range(n)if mat[i][j]and mat[i][j].is_ground]
  if not choices:break
  _,i,j=min(choices);mat[0],mat[i]=mat[i],mat[0];rows[0],rows[i]=rows[i],rows[0]
  for row in mat:row[0],row[j]=row[j],row[0]
  cols[0],cols[j]=cols[j],cols[0];p=mat[0][0];inv=dom.exquo(dom.one,p);top=mat[0]
  chosenr.append(rows.pop(0));chosenc.append(cols.pop(0));mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,m)];steps+=1
 print('RECT_UNIT_PIVOTS',steps,'REMAINDER',len(mat),len(mat[0]),flush=True)
 if len(chosenr)<rank:
  R=s.Matrix([[dom.to_sympy(v)for v in row]for row in mat]);R0=R.subs(point);cc=list(DomainMatrix.from_Matrix(R0).convert_to(s.QQ_I).rref()[1]);rr=list(DomainMatrix.from_Matrix(R0[:,cc].T).convert_to(s.QQ_I).rref()[1]);assert len(cc)==rank-len(chosenr);chosenr+=[rows[i]for i in rr];chosenc+=[cols[i]for i in cc]
 return chosenr,chosenc

def ordered_det(B,pars):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(B).convert_to(dom).to_list();fac=dom.one;n=len(mat)
 while n and mat[0][0]and mat[0][0].is_ground:
  p=mat[0][0];fac*=p;inv=dom.exquo(dom.one,p);top=mat[0];mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 print('ORDERED_REMAINDER',n,flush=True)
 if n<=4:
  from itertools import permutations
  print('REMAINDER_ENTRY_SIZES',[(len(v.terms()),max([sum(mon)for mon,co in v.terms()]or[0]))for row in mat for v in row],flush=True)
  val=dom.zero
  for perm in permutations(range(n)):
   v=dom.one
   for i,j in enumerate(perm):v*=mat[i][j]
   val+=(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))*v
  print('LEIBNIZ_DONE',len(val.terms()),flush=True)
 else:val=DomainMatrix(mat,(n,n),dom).det()
 print('DETERMINANT_DONE',flush=True)
 result=fac*val;lead=result.LC;ratios=[dom.domain.exquo(co,lead)for mon,co in result.terms()]
 if all(s.im(dom.domain.to_sympy(co))==0 for co in ratios):return dom.domain.to_sympy(lead)*s.factor(sum(dom.domain.to_sympy(co)*s.prod(p**e for p,e in zip(pars,mon))for (mon,_),co in zip(result.terms(),ratios)))
 return dom.to_sympy(result)
