exec(open('work/explore509_hilbert.py').read().split('for uv in [')[0])
from itertools import combinations,permutations
uv=1;vals=[]
for row in RR:
 va=[]
 for q in row:
  re,im=s.expand(q.subs(u,uv)).as_real_imag();q=s.cancel(re+ii*im);num,den=q.as_numer_denom();va.append(int(num)%p*pow(int(den)%p,-1,p)%p)
 vals.append(va)
R=nmod_mat(vals,p);one=nmod_mat([[int(j==k)for k in range(4)]for j in range(4)],p)
def kron(A,B):return nmod_mat([[int(A[i//B.nrows(),j//B.ncols()])*int(B[i%B.nrows(),j%B.ncols()])%p for j in range(A.ncols()*B.ncols())]for i in range(A.nrows()*B.nrows())],p)
def sub(M,rs,cs):return nmod_mat([[int(M[r,c])for c in cs]for r in rs],p)
P=nmod_mat([[1,0,1,0],[(1+ii)%p,0,(1-ii)%p,0],[0,(1-ii)*pow(2,-1,p)%p,0,(1+ii)*pow(2,-1,p)%p],[0,1,0,1]],p);assert P.det()!=0
for name,rel in [('original',R),('quantum_pair_basis',R*kron(P.inv(),P.inv()).transpose())]:
 count=0
 for perm in permutations(range(4)):
  inv=[4*a+b for a in range(4)for b in range(4)if perm.index(a)>perm.index(b)];normal=[j for j in range(16)if j not in inv];block=sub(rel,list(range(6)),inv)
  if not block.det():continue
  rules=-block.inv()*sub(rel,list(range(6)),normal);M=nmod_mat(16,16,p)
  for j in normal:M[j,j]=1
  for k,w in enumerate(inv):
   for l,v in enumerate(normal):M[w,v]=rules[k,l]
  L=kron(M,one);Q=kron(one,M);diff=L*Q*L-Q*L*Q;count+=1
  if diff==nmod_mat(64,64,p):print('BRAID_PASS',name,perm,flush=True)
 print('BASIS',name,'ORDERS_TESTED',count,flush=True)
