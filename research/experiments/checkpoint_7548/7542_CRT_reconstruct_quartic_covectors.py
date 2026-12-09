from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt,lcm
from flint import fmpz_mpoly
import json,hashlib,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);A=json.load(open('work/7521_canonical_twenty_point_quartic_kernel.json'));B=json.load(open('work/7541_virtual260_quartic_p1000000009.json'));assert A['word_rows']==B['word_rows']and A['monomials']==B['monomials']and A['variables']==B['variables']and A['nullity']==B['nullity']==29;assert A['kernel_canonical_free_coordinate_rows']==B['kernel_canonical_free_coordinate_rows'];p,q=A['prime'],B['prime'];M=p*q;inverse=pow(p,-1,q);words=A['word_rows'];nm=len(A['monomials']);nv=A['variables'];canonical=[]
for ac,bc in zip(A['canonical_rref_kernel'],B['canonical_rref_kernel']):
 ad=dict(ac);bd=dict(bc);canonical.append({i:(ad.get(i,0)+p*((bd.get(i,0)-ad.get(i,0))*inverse%q))%M for i in set(ad)|set(bd)})
known=json.load(open('work/7522_quartic_QQ_candidates.json'))['candidates'];wordindex={w:i for i,w in enumerate(words)};monoindex={tuple(m):i for i,m in enumerate(A['monomials'])};checks=0
for c in known:
 assert c['basis']=='canonical';expected={}
 for w in c['weights']:
  N=fmpz_mpoly(w['N'],ctx);scalar=Fraction(w['q'])
  for ex,co in N.to_dict().items():expected[wordindex[w['word']]*nm+monoindex[tuple(map(int,ex))]]=scalar*int(co)
 for i in set(expected)|set(canonical[c['column']]):
  z=expected.get(i,Fraction(0));assert z.denominator%p and z.denominator%q;assert z.numerator*pow(z.denominator,-1,M)%M==canonical[c['column']].get(i,0);checks+=1
anchor=decode('work/7372_exact_anchor_source_211.bin.gz')[211];assert 8858374144 not in anchor;K,T=37,29;sv=[int(F(K,T))for F in sf];assert all(sv)
def value(a):
 if a is None:return Fraction(0)
 x,e,F=a;v=x*int(F(K,T))
 for f,n in zip(sv,e):v*=Fraction(f)**n
 return v
av=[value(anchor.get(w))for w in words];mv=[K**a*T**b for a,b in A['monomials']]
def reconstruct(a,nb,db):
 if not a:return Fraction(0)
 r0,r1=M,a;t0,t1=0,1
 while abs(r1)>nb:z=r0//r1;r0,r1=r1,r0-z*r1;t0,t1=t1,t0-z*t1
 if not t1 or abs(t1)>db or gcd(r1,t1)!=1:return None
 c=Fraction(r1,t1);return c if(c.numerator-a*c.denominator)%M==0 else None
b=isqrt(M//2);bounds=[(b,b),(M//2000,999),(M//200,99),(M//20,9),(M//2,1),(999,M//2000)];results=[];candidates=[];oldcols={c['column']for c in known}
for j,col in enumerate(canonical):
 attempts=[]
 for nb,db in bounds:
  vals={i:reconstruct(v,nb,db)for i,v in col.items()};failed=sum(v is None for v in vals.values());attempts.append(dict(numerator_bound=str(nb),denominator_bound=str(db),failed_coefficients=failed))
  if failed:continue
  residual=sum((co*mv[i%nm]*av[i//nm]for i,co in vals.items()),Fraction(0));attempts[-1]['extra_actual_anchor_QQ_point_zero']=not residual
  if residual:continue
  weights=[]
  for i,w in enumerate(words):
   qs=[vals.get(i*nm+mb,Fraction(0))for mb in range(nm)]
   if not any(qs):continue
   den=lcm(*(x.denominator for x in qs));N=ctx.from_dict({tuple(m):int(co*den)for m,co in zip(A['monomials'],qs)if co});weights.append(dict(word=w,q=str(Fraction(1,den)),N=str(N),powers=[0]*15))
  candidates.append(dict(basis='canonical_CRT',column=j,previously_global_verified=j in oldcols,weights=weights,numerator_bound=str(nb),denominator_bound=str(db),full_polynomial_and_global_actual_identity_check_pending=j not in oldcols));break
 results.append(dict(column=j,attempts=attempts));print('CRT_QUARTIC_QQ_RECON',j,'balanced_failed',attempts[0]['failed_coefficients'],'accepted',bool(candidates and candidates[-1]['column']==j),flush=True)
r=dict(status='TWO_INDEPENDENT_PRIME_CANONICAL_QUARTIC_KERNEL_CRT_QQ_RECONSTRUCTION_EXTRA_ANCHOR_POINT_ONLY',primes=[p,q],modulus=str(M),variables=nv,nullity=29,word_rows=words,monomials=A['monomials'],canonical_free_coordinate_rows=A['kernel_canonical_free_coordinate_rows'],known_six_global_QQ_coefficients_cross_prime_equal_checks=checks,candidates=candidates,results=results,canonical_CRT_kernel=[[[i,str(v)]for i,v in sorted(c.items())if v]for c in canonical],extra_actual_anchor_point=[K,T],seconds=time.monotonic()-start,scope='CRT coefficients and one additional exact source-anchor point only. Newly reconstructed candidates need all polynomial source-anchor and full634source+3target checks. No row projection or new AS classification claim.');Path('work/7542_two_prime_quartic_QQ_candidates.json').write_text(json.dumps(r,indent=2)+'\n');print('CRT_QUARTIC_CANDIDATES',len(candidates),'new',sum(not c['previously_global_verified']for c in candidates),r['seconds'],flush=True)
