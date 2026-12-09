from pathlib import Path
from flint import nmod_mat
from fractions import Fraction
from math import gcd,isqrt
import json,time
start=time.monotonic();D=json.load(open('work/7344_degree2_raw.json'));P=D['prime'];nv=D['variables'];dim=D['modular_nullity'];nm=len(D['monomials']);B=nmod_mat(dim,nv,P)
for i,col in enumerate(D['complete_modular_kernel']):
 for j,v in col:B[i,j]=v
bound=isqrt(P//2)
def rr(a):
 if not a:return Fraction(0)
 r0,r1=P,a;t0,t1=0,1
 while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if not t1 or abs(t1)>bound or gcd(r1,t1)!=1:return None
 c=Fraction(r1,t1);return c if(c.numerator-a*c.denominator)%P==0 else None
orders=[]
for degree_order in [-1,1]:
 for word_order in [1,-1]:
  order=sorted(range(nv),key=lambda j:(degree_order*sum(D['monomials'][j%nm]),word_order*(j//nm),j%nm));orders.append((f'degree{degree_order}_word{word_order}',order))
orders +=[('reverse_word_major',list(reversed(range(nv)))),('forward_word_major',list(range(nv)))];results=[]
for name,order in orders:
 print('BEGIN_KERNEL_BASIS_RREF',name,flush=True);R,rank=nmod_mat([[int(B[i,j])for j in order]for i in range(dim)],P).rref();assert rank==dim;records=[];pivots=[]
 for i in range(dim):
  sparse=sorted((order[j],int(R[i,j]))for j in range(nv)if int(R[i,j]));pivot=next(j for j in range(nv)if int(R[i,j]));pivots.append(order[pivot]);records.append((len({j//nm for j,v in sparse}),len(sparse),i,order[pivot],sparse))
 records.sort();selected=[]
 for ws,nnz,row,pivot,sparse in records[:12]:
  co=[Fraction(0)]*nv;good=True
  for j,v in sparse:
   c=rr(v)
   if c is None:good=False;break
   co[j]=c
  selected.append(dict(row_index=row,pivot_variable=pivot,word_support=ws,nonzero_coefficients=nnz,sparse_coefficients=sparse,single_prime_QQ_reconstruction=[str(c)for c in co]if good else None,exact_anchor_ZZ_and_full_augmented_checks_pending=True))
 results.append(dict(name=name,order=order,pivot_variables=pivots,rank=rank,minimum_word_support=records[0][0],minimum_nonzero_coefficients=min(x[1]for x in records),selected=selected));print('BASIS_RREF_RESULT',name,'word_supports',[x['word_support']for x in selected],'QQreconstructed',sum(x['single_prime_QQ_reconstruction']is not None for x in selected),flush=True)
 Path('work/7356_sparsified_degree2_kernel_bases.json').write_text(json.dumps(dict(status='FINITE_POLYNOMIAL_KERNEL_BASIS_RREF_REORDERED_RECONSTRUCTION_PROPOSALS_ONLY',prime=P,variables=nv,dimension=dim,degree=2,monomials=D['monomials'],known_unit_row_weights=D['known_unit_row_weights'],source_anchors=D['source_anchors'],results=results,seconds=time.monotonic()-start,scope='Different canonical bases of the same GF kernel ofnecessary constraints. No characteristic-zero identity until QQ reconstruction and exact all-source checks.'),indent=2)+'\n')
print('DONE_KERNEL_BASIS_SPARSIFICATION',time.monotonic()-start,flush=True)
