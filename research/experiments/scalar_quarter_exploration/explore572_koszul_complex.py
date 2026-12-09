import json,time
from pathlib import Path
from itertools import combinations,product
from flint import nmod_mat
from fractions import Fraction
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());pairs=list(combinations(range(4),2));N=[[Fraction(v)for v in row]for row in D['kernel']]

def run(p,ii,uv,maxdeg=9):
 def mod(c):c=Fraction(c);return c.numerator%p*pow(c.denominator%p,-1,p)%p
 z=[0]*18
 for j in[3,6,7,17]:z[j]=1
 for j,v in{14:uv,15:2*uv**2,12:2*uv**2,2:-4*uv**3,1:4*uv**3,9:-pow(2*uv**2,-1,p),0:(1+8*uv**4)*pow(2*uv**2,-1,p),11:2*uv,5:2*uv}.items():z[j]=v%p
 C=nmod_mat(12,12,p)
 for k,(a,b)in enumerate(combinations(range(12),2)):
  co=sum(mod(N[j][k])*z[j]for j in range(18))%p;C[a,b]=co;C[b,a]=-co%p
 def sub(M,rs,cs):return nmod_mat([[int(M[a,b])for b in cs]for a in rs],p)
 A=sub(C,list(range(6)),list(range(6)));Th=(sub(C,list(range(6,12)),list(range(6)))*A.inv())*ii;R=[[0]*16 for _ in range(6)];Z=nmod_mat(16,12,p)
 for j,(a,b)in enumerate(pairs):
  R[j][4*a+b]=R[j][4*b+a]=pow(2,-1,p);Z[4*a+b,j]=Z[4*b+a,j]=pow(2,-1,p);Z[4*a+b,6+j]=ii;Z[4*b+a,6+j]=-ii%p
  for k,(a,b)in enumerate(pairs):R[j][4*a+b]=(R[j][4*a+b]+int(Th[k,j]))%p;R[j][4*b+a]=(R[j][4*b+a]-int(Th[k,j]))%p
 W=Z*C*Z.transpose();w=[int(W[a,b])for a in range(16)for b in range(16)];L=[[[w[64*k+16*a+4*b+t]+w[64*k+16*b+4*a+t]for a,b in pairs]for t in range(4)]for k in range(4)]
 dims=[1,4];trans=[None,[[int(a==b)for b in range(4)]for a in range(4)]];rank2={};rank3={};records=[]
 for n in range(2,maxdeg+1):
  width=4*dims[-1];rows=[]
  for a in range(dims[-2]):
   for rel in R:
    row=[0]*width
    for k,l in product(range(4),repeat=2):
     co=rel[4*k+l]
     if co:
      for b,v in enumerate(trans[-1][4*a+k]):row[4*b+l]=(row[4*b+l]+co*v)%p
    rows.append(row)
  red,rank=nmod_mat(rows,p).rref();piv=[next(k for k in range(width)if red[j,k])for j in range(rank)];free=[k for k in range(width)if k not in piv];pos={k:j for j,k in enumerate(free)};TT=[[0]*len(free)for _ in range(width)]
  for k in free:TT[k][pos[k]]=1
  for j,k in enumerate(piv):
   for ell in free:TT[k][pos[ell]]=-int(red[j,ell])%p
  dims.append(len(free));trans.append(TT);print('FIELD',p,'U',uv,'A_DEGREE',n,'DIM',len(free),flush=True)
  # d(n,2): A_n^* tensor E2 -> A_(n-1)^* tensor E3.
  rows=[]
  for a in range(dims[n-1]):
   for t in range(4):
    rows.append([sum(trans[n][4*a+k][b]*L[k][t][s]for k in range(4))%p for b in range(dims[n])for s in range(6)])
  M=nmod_mat(rows,p);_,rk=M.rref();rank2[n]=rk
  M3=nmod_mat([[(-ii*trans[n][4*a+l][b])%p for b in range(dims[n])for l in range(4)]for a in range(dims[n-1])],p);_,r3=M3.rref();rank3[n]=r3
  if n>=3:
   prev=nmod_mat([[(-ii*trans[n-1][4*a+l][b])%p for b in range(dims[n-1])for l in range(4)]for a in range(dims[n-2])],p);assert prev*M==nmod_mat(prev.nrows(),M.ncols(),p)
   hom3=4*dims[n-1]-rank3[n-1]-rank2[n];records.append({'homological_degree':n-1,'internal_degree':n+2,'koszul_complex_homology':hom3});print('KOSZUL_HOMOLOGY',n-1,n+2,hom3,'MIDDLE_RANK',rk,flush=True)
   if hom3:break
 Path(f'work/572_koszul_{p}_{uv}.json').write_text(json.dumps({'field':p,'i':ii,'u':uv,'A_dimensions':dims,'ranks2':rank2,'ranks3':rank3,'homology':records},indent=2)+'\n')
for p,ii,uv in[(1009,469,1),(73,27,17)]:run(p,ii,uv)
