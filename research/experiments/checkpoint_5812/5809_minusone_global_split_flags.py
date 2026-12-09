from pathlib import Path
import json,time,itertools
from flint import fmpq,fmpq_poly
st=time.monotonic();z=fmpq_poly([]);o=fmpq_poly([1])
def poly(cs):return fmpq_poly([fmpq(c)for c in cs])
def ident(n):return [[o if i==j else z for j in range(n)]for i in range(n)]
def product(A,B):return [[sum((a*B[k][j]for k,a in enumerate(row)),z)for j in range(len(B[0]))]for row in A]
def trans(A):return list(map(list,zip(*A)))
def split_rows(M):
 A=[row[:]for row in M];m,n=len(A),len(A[0]);U,V,Vi=ident(m),ident(n),ident(n);ops=[]
 def rowswap(i,j):A[i],A[j]=A[j],A[i];U[i],U[j]=U[j],U[i];ops.append(['swap_rows',i,j])
 def rowadd(i,j,q):A[i]=[a+q*b for a,b in zip(A[i],A[j])];U[i]=[a+q*b for a,b in zip(U[i],U[j])];ops.append(['add_row',i,j,list(map(str,q.coeffs()))])
 def colswap(i,j):
  for mat in[A,V]:
   for row in mat:row[i],row[j]=row[j],row[i]
  Vi[i],Vi[j]=Vi[j],Vi[i];ops.append(['swap_columns',i,j])
 def coladd(i,j,q):
  for mat in[A,V]:
   for row in mat:row[i]+=q*row[j]
  Vi[j]=[a-q*b for a,b in zip(Vi[j],Vi[i])];ops.append(['add_column',i,j,list(map(str,q.coeffs()))])
 for k in range(m):
  choices=[(A[i][j].degree(),i,j)for i in range(k,m)for j in range(k,n)if A[i][j]];assert choices;_,i,j=min(choices)
  if i!=k:rowswap(k,i)
  if j!=k:colswap(k,j)
  for repeat in range(200):
   moved=False
   for i in range(k+1,m):
    if A[i][k]:
     q,r=divmod(A[i][k],A[k][k]);rowadd(i,k,-q)
     if r:rowswap(k,i)
     moved=True;break
   if moved:continue
   for j in range(k+1,n):
    if A[k][j]:
     q,r=divmod(A[k][j],A[k][k]);coladd(j,k,-q)
     if r:colswap(k,j)
     moved=True;break
   if moved:continue
   bad=next(((i,j)for i in range(k+1,m)for j in range(k+1,n)if A[i][j]%A[k][k]),None)
   if bad:rowadd(k,bad[0],o);continue
   break
  else:raise AssertionError('SMITH_LOOP_LIMIT')
  assert A[k][k].degree()==0,A[k][k];c=A[k][k][0];A[k]=[a/c for a in A[k]];U[k]=[a/c for a in U[k]];ops.append(['scale_row',k,str(1/c)])
 expected=[[o if i==j else z for j in range(n)]for i in range(m)];assert A==expected and product(product(U,M),V)==expected and product(V,Vi)==ident(n)and product(Vi,V)==ident(n);return U,V,Vi,ops
M=[[poly(p)for p in row]for row in json.load(open('work/5808_minusone_regular_five_rows.json'))['polynomial_rows']];plane=[[poly(p)for p in row]for row in json.load(open('work/5801_minusone_simple_plane_flat_limit.json'))['weighted_plane_coefficients']];U,V,Vi,ops=split_rows(M);B=[row[5:]for row in V];C=product([row for row in Vi[5:]],plane);U3,V7,Vi7,ops2=split_rows(trans(C));Bnew=product(B,trans(Vi7));left=product(trans(V7),Vi[5:]);assert product(left,Bnew)==ident(7);assert product(M,Bnew)==[[z]*7 for i in range(5)];coords=product(left,plane);assert all(not p for row in coords[3:]for p in row)
def determinant(A):
 out=z;n=len(A)
 for perm in itertools.permutations(range(n)):
  v=fmpq_poly([(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))])
  for i in range(n):v*=A[i][perm[i]]
  out+=v
 return out
assert determinant(coords[:3]).degree()==0 and determinant(coords[:3]);enc=lambda A:[[list(map(str,p.coeffs()))for p in row]for row in A];out={'status':'PASS_GLOBAL_POLYNOMIAL_SEVEN_SPACE_WITH_SIMPLE_PLANE_COORDINATE_FLAG','kernel_basis_12by7':enc(Bnew),'left_inverse_7by12':enc(left),'plane_coordinates_7by3':enc(coords),'fiveL_smith_U':enc(U),'fiveL_smith_V':enc(V),'fiveL_smith_Vinverse':enc(Vi),'fiveL_smith_operations':ops,'plane_smith_U':enc(U3),'plane_smith_V':enc(V7),'plane_smith_Vinverse':enc(Vi7),'plane_smith_operations':ops2,'all_matrix_products_exact':True,'all_tau_kernel_and_plane_embeddings_split':True,'simple_plane_is_last_four_coordinates_zero':True,'seconds':time.monotonic()-st};Path('work/5809_minusone_global_split_flags.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'degrees',max(p.degree()for row in Bnew for p in row),'ops',len(ops),len(ops2),'seconds',out['seconds'],flush=True)
