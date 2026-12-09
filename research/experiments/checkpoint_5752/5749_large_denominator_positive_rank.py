from pathlib import Path
import json,gzip,sys,time,itertools,math
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly,nmod_mat
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();m=build_double_cubic_point_model('.');src=m['normalized_sources'];cols=json.load(gzip.open('work/5670_double_point_witnesses/tau9.json.gz','rt'))['selected_source_columns'];mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});wh={ex:i for i,ex in enumerate(mons)}
def vector(q):
 d={}
 for ex,c in q.to_dict().items():d.setdefault(wh[ex[:12]],{})[ex[12]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in d.items()}
sv=[vector(src[k])for k in cols];factors=json.load(open('work/5748_large_denominator_factors.json'))['factors'];records=[]
for ix,factor in enumerate(factors):
 cs=[fmpq(v)for v in factor['coefficients']];den=math.lcm(*(int(c.denominator)for c in cs));ics=[int(c*den)for c in cs];g=math.gcd(*ics);ics=[v//g for v in ics];success=None;tried=[];prime=1009
 for attempt in range(10):
  if ics[-1]%prime==0:prime=int(S.nextprime(prime));continue
  fp=nmod_poly([v%prime for v in ics],prime);_,fac=fp.factor();roots=[-int(p[0])*pow(int(p[1]),-1,prime)%prime for p,e in fac if p.degree()==1]
  if not roots:prime=int(S.nextprime(prime));continue
  at=roots[0]
  def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  rows=[]
  for v in sv:
   row=[0]*1365
   for i,p in v.items():row[i]=sum(md(c)*pow(at,j,prime)for j,c in enumerate(p.coeffs()))%prime
   rows.append(row)
  A=nmod_mat(rows,prime);R,rank=A.rref();tried.append({'prime':prime,'tau_root':at,'rank':rank});print('LARGE_FACTOR_RANK',ix,'degree',len(ics)-1,prime,at,rank,time.monotonic()-st,flush=True)
  if rank==1128:
   piv=[next(j for j in range(1365)if R[i,j])for i in range(rank)];success={'prime':prime,'tau_root':at,'rank':rank,'selected_monomial_rows':piv};break
  if len(tried)>=3:break
  prime=int(S.nextprime(prime))
 records.append({'factor_index':ix,'primitive_integer_coefficients':list(map(str,ics)),'degree':len(ics)-1,'positive_full_rank_witness':success,'attempts':tried})
 Path('work/5749_large_denominator_positive_rank.json').write_text(json.dumps({'status':'POSITIVE_RANK_WITNESSES_PARTIAL_CLOSED_EXTENSION_ONLY','target_rank':1128,'records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
