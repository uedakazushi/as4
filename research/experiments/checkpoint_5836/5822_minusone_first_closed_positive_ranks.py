from pathlib import Path
import json,gzip,sys,time,itertools,math
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly,nmod_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
st=time.monotonic();m=import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model('.',-1,-1);cols=json.load(gzip.open('work/5796_minusone_tau9_linear_witness.json.gz','rt'))['selected_source_columns'];q=sum((p for j,p in enumerate(m['normalized_sources'])if j not in cols),m['tc'].constant(0));mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});where={ex:i for i,ex in enumerate(mons)}
def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(where[ex[:12]],{})[ex[12]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
sv=[vector(m['normalized_sources'][k])for k in cols]+[vector(q)];factors=json.load(open('work/5815_minusone_combined_polynomial_identity.json'))['denominator_factors'];records=[]
for fi,fac in enumerate(factors):
 f=fmpq_poly([fmpq(c)for c in fac['coefficients']]);cs=f.coeffs()
 if f.degree()==1 and-f[0]/f[1]in[0,2,4]:records.append({'factor_index':fi,'coefficients':fac['coefficients'],'skip':'tau0/2/4 separate'});continue
 den=math.lcm(*(int(c.denominator)for c in cs));ics=[int(c*den)for c in cs];g=math.gcd(*ics);ics=[c//g for c in ics];p=1009;tried=[];good=None
 for attempt in range(100):
  if not ics[-1]%p:p=int(S.nextprime(p));continue
  _,fs=nmod_poly([c%p for c in ics],p).factor();roots=[-int(v[0])*pow(int(v[1]),-1,p)%p for v,e in fs if v.degree()==1]
  if not roots:p=int(S.nextprime(p));continue
  at=roots[0]
  def md(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p
  rows=[]
  for v in sv:
   row=[0]*1365
   for i,pv in v.items():row[i]=sum(md(c)*pow(at,j,p)for j,c in enumerate(pv.coeffs()))%p
   rows.append(row)
  AM=nmod_mat(rows,p);rank=AM.rank();tried.append({'prime':p,'tau_root':at,'rank':rank});print('MINUSONE_FIRST_CLOSED_RANK',fi,f.degree(),p,at,rank,time.monotonic()-st,flush=True)
  if rank==1128:good=tried[-1];break
  if len(tried)>=3:break
  p=int(S.nextprime(p))
 records.append({'factor_index':fi,'primitive_integer_coefficients':list(map(str,ics)),'degree':f.degree(),'positive_full_rank_witness':good,'attempts':tried});Path('work/5822_minusone_first_closed_positive_ranks.json').write_text(json.dumps({'status':'FIRST_CLOSED_FACTOR_COVER_IN_PROGRESS','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
print('MINUSONE_FIRST_CLOSED_COVER_DONE','uncovered',[r['factor_index']for r in records if'positive_full_rank_witness'in r and not r['positive_full_rank_witness']],time.monotonic()-st,flush=True)
