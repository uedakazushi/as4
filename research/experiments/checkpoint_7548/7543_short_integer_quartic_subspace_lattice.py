from pathlib import Path
from math import gcd
from functools import reduce
from flint import fmpz_mat,fmpq_mat
import json,random,time,hashlib
start=time.monotonic()
def recover(basis,free,nvars,modulus,probe_count,seed,limit):
 d=len(basis);eligible=sorted(set().union(*(set(c)for c in basis))-set(free));rng=random.Random(seed);probes=sorted(rng.sample(eligible,min(probe_count,len(eligible))));n=d+len(probes);A=fmpz_mat(n,n)
 for j,col in enumerate(basis):
  A[j,j]=1
  for i,c in enumerate(probes):
   v=col.get(c,0)%modulus;A[j,d+i]=v if v<=modulus//2 else v-modulus
 for i in range(len(probes)):A[d+i,d+i]=modulus
 R,U=A.lll(transform=True,delta=0.99,eta=0.51);assert U*A==R;eligible_all=sorted(set().union(*(set(c)for c in basis)));found=[];seen=set();records=[]
 for row in range(n):
  a=[int(R[row,j])for j in range(d)]
  if not any(a):continue
  for i,c in enumerate(probes):assert(int(R[row,d+i])-sum(x*basis[j].get(c,0)for j,x in enumerate(a)))%modulus==0
  full={}
  for c in eligible_all:
   v=sum(x*basis[j].get(c,0)for j,x in enumerate(a))%modulus
   if v>modulus//2:v-=modulus
   if v:full[c]=v
  maximum=max(map(abs,full.values()),default=0);records.append(dict(lattice_row=row,max_abs_full_coefficient=str(maximum),nonzero_coefficients=len(full)))
  if not full or maximum>limit:continue
  content=reduce(gcd,(abs(v)for v in full.values()));assert gcd(content,modulus)==1;sign=1 if full[min(full)]>0 else-1;full={c:v//content*sign for c,v in full.items()};identity=tuple(sorted(full.items()))
  if identity in seen:continue
  seen.add(identity)
  for c,v in full.items():assert(v-sum(full.get(free[j],0)*basis[j].get(c,0)for j in range(d)))%modulus==0
  found.append(dict(lattice_row=row,coefficients=full,max_abs_coefficient=max(map(abs,full.values()))));print('SHORT_LATTICE_VECTOR',row,'support',len(full),'max',max(map(abs,full.values())),flush=True)
 return found,dict(probes=probes,lattice_dimension=n,exact_LLL_transform_product_verified=True,all_reduced_probe_congruences_verified=True,rows=records)
# Independent small rational-subspace fixture with an exact integer generating pair.
p=1000003;q=1000033;mod=p*q;G=[[3,1,2,5,7],[1,4,0,-3,2]];det=11;inverse=pow(det,-1,mod);canon=[{},{}]
for c in range(5):canon[0][c]=((4*G[0][c]-G[1][c])*inverse)%mod;canon[1][c]=((-G[0][c]+3*G[1][c])*inverse)%mod
small,control=recover(canon,[0,1],5,mod,3,7543,100000);assert len(small)>=2 and fmpz_mat([[c['coefficients'].get(i,0)for i in range(5)]for c in small]).rank()==2
for c in small:assert fmpz_mat(G+[[c['coefficients'].get(i,0)for i in range(5)]]).rank()==2
Path('work/7543_subspace_lattice_independent_control.json').write_text(json.dumps(dict(status='PASS_INDEPENDENT_INTEGER_GENERATOR_QQ_SUBSPACE_MODULAR_CANONICAL_BASIS_LLL_ALL_FULL_VECTOR_SPANS_AND_TRANSFORM',recovered_vectors=len(small),control=control),indent=2)+'\n')
D=json.load(open('work/7542_two_prime_quartic_QQ_candidates.json'));M=int(D['modulus']);basis=[{i:int(v)for i,v in c}for c in D['canonical_CRT_kernel']];free=D['canonical_free_coordinate_rows'];nvars=D['variables'];found,meta=recover(basis,free,nvars,M,96,7543,10**13);knowncols=[c['column']for c in D['candidates']if c['previously_global_verified']];rows=[[int(i==j)for j in range(29)]for i in knowncols];selected=[];rank=fmpz_mat(rows).rank()
for c in sorted(found,key=lambda c:(c['max_abs_coefficient'],len(c['coefficients']),c['lattice_row'])):
 r=[c['coefficients'].get(i,0)for i in free];newrank=fmpz_mat(rows+[r]).rank()
 if newrank>rank:rows.append(r);selected.append(c);rank=newrank
 if rank==29:break
minor=fmpz_mat(rows).det()if len(rows)==29 else None;monos=D['monomials'];nm=len(monos);words=D['word_rows'];candidates=[]
for c in selected:
 weights=[]
 for i,w in enumerate(words):
  terms=[(tuple(m),c['coefficients'].get(i*nm+mb,0))for mb,m in enumerate(monos)];terms=[(m,v)for m,v in terms if v]
  if terms:weights.append(dict(word=w,q='1',N=' + '.join(str(v)+'*k^'+str(m[0])+'*tau^'+str(m[1])for m,v in terms),powers=[0]*15))
 candidates.append(dict(basis='short_integer_subspace_lattice',lattice_row=c['lattice_row'],weights=weights,max_abs_coefficient=c['max_abs_coefficient'],full_polynomial_and_all_actual_source_target_checks_pending=True))
report=dict(status='SHORT_INTEGER_LIFTS_OF_TWO_PRIME_QUARTIC_NECESSARY_SUBSPACE_GLOBAL_CHECKS_PENDING',modulus=str(M),necessary_kernel_dimension=29,known_six_global_relation_free_columns=knowncols,new_QQ_independent_candidates=len(candidates),combined_known_and_new_free_coordinate_rank=rank,nonzero_full29_free_minor_determinant=None if minor is None else str(minor),candidates=candidates,all_short_vectors=[dict(lattice_row=c['lattice_row'],max_abs_coefficient=c['max_abs_coefficient'],coefficient_support=len(c['coefficients']))for c in found],lattice_certificate=meta,input_CRT_sha256=hashlib.file_digest(open('work/7542_two_prime_quartic_QQ_candidates.json','rb'),'sha256').hexdigest(),seconds=time.monotonic()-start,scope='Integer lattice candidate discovery only. Every new covector requires full polynomial anchor identities and all634source+3target checks. LLL or a modular kernel alone proves no global row relation or classification.');Path('work/7543_short_integer_quartic_candidates.json').write_text(json.dumps(report,indent=2)+'\n');print('SHORT_INTEGER_NEW_CANDIDATES',len(candidates),'combined_rank',rank,'seconds',report['seconds'],flush=True)
