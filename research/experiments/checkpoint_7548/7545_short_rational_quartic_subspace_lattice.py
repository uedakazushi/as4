from pathlib import Path
from fractions import Fraction
from math import gcd,lcm,isqrt
from functools import reduce
from flint import fmpz_mat,fmpq_mat,fmpz_mpoly_ctx
import json,random,time,hashlib
start=time.monotonic();polyctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex')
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
  def reconstruct(z):
   bound=isqrt(modulus//2);r0,r1=modulus,z%modulus;t0,t1=0,1
   if not r1:return Fraction(0)
   while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
   if not t1 or abs(t1)>bound or gcd(r1,t1)!=1:return None
   q=Fraction(r1,t1);return q if(q.numerator-z*q.denominator)%modulus==0 else None
  rational={c:reconstruct(v)for c,v in full.items()};failed=sum(v is None for v in rational.values());records.append(dict(lattice_row=row,failed_full_rational_reconstructions=failed,nonzero_coefficients=len(full)))
  if failed or not rational:continue
  if any(rational.get(free[j],Fraction(0))!=a[j]for j in range(d)):continue
  maximum=max(max(abs(v.numerator),v.denominator)for v in rational.values())
  if maximum>limit:continue
  first=rational[min(rational)];identity=tuple((c,str(v/first))for c,v in sorted(rational.items()))
  if identity in seen:continue
  seen.add(identity)
  for c,v in rational.items():assert(v.numerator*pow(v.denominator,-1,modulus)-sum(a[j]*basis[j].get(c,0)for j in range(d)))%modulus==0
  found.append(dict(lattice_row=row,coefficients=rational,max_abs_coefficient=maximum));print('SHORT_RATIONAL_LATTICE_VECTOR',row,'support',len(rational),'height',maximum,flush=True)
 return found,dict(probes=probes,lattice_dimension=n,exact_LLL_transform_product_verified=True,all_reduced_probe_congruences_verified=True,rows=records)
# Independent small rational-subspace fixture with an exact integer generating pair.
p=1000003;q=1000033;mod=p*q;G=[[3,1,2,5,7],[1,4,0,-3,2]];det=11;inverse=pow(det,-1,mod);canon=[{},{}]
for c in range(5):canon[0][c]=((4*G[0][c]-G[1][c])*inverse)%mod;canon[1][c]=((-G[0][c]+3*G[1][c])*inverse)%mod
small,control=recover(canon,[0,1],5,mod,3,7543,100000)
def integerrow(c,n):
 den=lcm(*(v.denominator for v in c['coefficients'].values()));return[int(c['coefficients'].get(i,Fraction(0))*den)for i in range(n)]
smallgood=[c for c in small if fmpz_mat(G+[integerrow(c,5)]).rank()==2];assert len(smallgood)>=2 and fmpz_mat([integerrow(c,5)for c in smallgood]).rank()==2
Path('work/7545_subspace_rational_lattice_independent_control.json').write_text(json.dumps(dict(status='PASS_RATIONAL_SUBSPACE_LATTICE_RECONSTRUCTION_WITH_EXACT_ACCEPTED_QQ_SPAN_CHECKS',raw_reconstruction_candidates=len(small),exact_QQ_span_accepted_vectors=len(smallgood),rejected_small_fixture_candidates=len(small)-len(smallgood),control=control),indent=2)+'\n')
D=json.load(open('work/7542_two_prime_quartic_QQ_candidates.json'));M=int(D['modulus']);basis=[{i:int(v)for i,v in c}for c in D['canonical_CRT_kernel']];free=D['canonical_free_coordinate_rows'];nvars=D['variables'];found,meta=recover(basis,free,nvars,M,96,7543,10**13);knowncols=[c['column']for c in D['candidates']if c['previously_global_verified']];rows=[[int(i==j)for j in range(29)]for i in knowncols];selected=[];rank=fmpz_mat(rows).rank()
for c in sorted(found,key=lambda c:(c['max_abs_coefficient'],len(c['coefficients']),c['lattice_row'])):
 r=[int(c['coefficients'].get(i,0))for i in free];newrank=fmpz_mat(rows+[r]).rank()
 if newrank>rank:rows.append(r);selected.append(c);rank=newrank
 if rank==29:break
minor=fmpz_mat(rows).det()if len(rows)==29 else None;monos=D['monomials'];nm=len(monos);words=D['word_rows'];candidates=[]
for c in selected:
 weights=[]
 for i,w in enumerate(words):
  terms=[(tuple(m),c['coefficients'].get(i*nm+mb,0))for mb,m in enumerate(monos)];terms=[(m,v)for m,v in terms if v]
  if terms:
   den=lcm(*(v.denominator for m,v in terms));N=polyctx.from_dict({m:int(v*den)for m,v in terms});weights.append(dict(word=w,q=str(Fraction(1,den)),N=str(N),powers=[0]*15))
 candidates.append(dict(basis='short_integer_subspace_lattice',lattice_row=c['lattice_row'],weights=weights,max_abs_coefficient=c['max_abs_coefficient'],full_polynomial_and_all_actual_source_target_checks_pending=True))
report=dict(status='SHORT_RATIONAL_LIFTS_OF_TWO_PRIME_QUARTIC_NECESSARY_SUBSPACE_GLOBAL_CHECKS_PENDING',modulus=str(M),necessary_kernel_dimension=29,known_six_global_relation_free_columns=knowncols,new_QQ_independent_candidates=len(candidates),combined_known_and_new_free_coordinate_rank=rank,nonzero_full29_free_minor_determinant=None if minor is None else str(minor),candidates=candidates,all_short_vectors=[dict(lattice_row=c['lattice_row'],max_abs_coefficient=c['max_abs_coefficient'],coefficient_support=len(c['coefficients']))for c in found],lattice_certificate=meta,input_CRT_sha256=hashlib.file_digest(open('work/7542_two_prime_quartic_QQ_candidates.json','rb'),'sha256').hexdigest(),seconds=time.monotonic()-start,scope='Rational subspace lattice candidate discovery only. Every new covector requires full polynomial anchor identities and all634source+3target checks. LLL or a modular kernel alone proves no global row relation or classification.');Path('work/7545_short_rational_quartic_candidates.json').write_text(json.dumps(report,indent=2)+'\n');print('SHORT_RATIONAL_NEW_CANDIDATES',len(candidates),'combined_rank',rank,'seconds',report['seconds'],flush=True)
