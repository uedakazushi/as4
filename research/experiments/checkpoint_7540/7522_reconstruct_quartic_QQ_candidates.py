from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt,lcm
from flint import fmpz_mpoly
import json,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);D=json.load(open('work/7521_canonical_twenty_point_quartic_kernel.json'));P=D['prime'];nv=D['variables'];nm=len(D['monomials']);words=D['word_rows'];anchor=decode('work/7372_exact_anchor_source_211.bin.gz')[211];K,T=31,23;sv=[int(F(K,T))for F in sf];assert all(sv)
def value(a):
 if a is None:return Fraction(0)
 q,e,F=a;v=q*int(F(K,T))
 for f,n in zip(sv,e):v*=Fraction(f)**n
 return v
# This source is unchanged by the first projection; verify its first pivot coefficient is exactly zero.
assert 8858374144 not in anchor;av=[value(anchor.get(w))for w in words];mv=[K**a*T**b for a,b in D['monomials']]
def reconstruct(a,Nbound,Dbound):
 if not a:return Fraction(0)
 r0,r1=P,a;s0,s1=0,1
 while abs(r1)>Nbound:q=r0//r1;r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1
 if not s1 or abs(s1)>Dbound or gcd(r1,s1)!=1:return None
 c=Fraction(r1,s1);return c if(c.numerator-a*c.denominator)%P==0 else None
bounds=[(isqrt(P//2),isqrt(P//2)),(500000,999),(4999999,100),(49999999,10),(499999999,1),(999,500000)];results=[];candidates=[]
for basisname,kernel in [('original',D['complete_modular_kernel']),('canonical',D['canonical_rref_kernel'])]:
 for j,col in enumerate(kernel):
  attempts=[]
  for nb,db in bounds:
   vals={i:reconstruct(v,nb,db)for i,v in col};fails=sum(v is None for v in vals.values());attempts.append(dict(numerator_bound=nb,denominator_bound=db,failed_coefficients=fails))
   if fails:continue
   pointsum=sum((q*mv[i%nm]*av[i//nm]for i,q in vals.items()),Fraction(0));attempts[-1]['extra_actual_anchor_QQ_point_zero']=not pointsum
   if pointsum:continue
   weights=[]
   for ii,w in enumerate(words):
    qs=[vals.get(ii*nm+mb,Fraction(0))for mb in range(nm)]
    if not any(qs):continue
    den=lcm(*(q.denominator for q in qs));poly=ctx.from_dict({tuple(m):int(q*den)for m,q in zip(D['monomials'],qs)if q});weights.append(dict(word=w,q=str(Fraction(1,den)),N=str(poly),powers=[0]*15))
   candidates.append(dict(basis=basisname,column=j,numerator_bound=nb,denominator_bound=db,weights=weights,extra_actual_anchor_point=[K,T],full_polynomial_anchor_check_pending=True));break
  results.append(dict(basis=basisname,column=j,support_coefficients=len(col),attempts=attempts));print('QUARTIC_QQ_RECON',basisname,j,'balanced_fails',attempts[0]['failed_coefficients'],'candidate',bool(candidates and candidates[-1]['basis']==basisname and candidates[-1]['column']==j),flush=True)
r=dict(status='BOUNDED_QUARTIC_QQ_RECONSTRUCTION_EXTRA_ANCHOR_POINT_CANDIDATES_ONLY',prime=P,candidates=candidates,results=results,seconds=time.monotonic()-start,scope='QQ coefficient lifts with one additional exact source-anchor evaluation only. Full polynomial anchor and all634source+3target identities remain required. A failed height bound is not nonexistence.');Path('work/7522_quartic_QQ_candidates.json').write_text(json.dumps(r,indent=2)+'\n');print('QUARTIC_QQ_POINT_CANDIDATES',len(candidates),r['seconds'],flush=True)
