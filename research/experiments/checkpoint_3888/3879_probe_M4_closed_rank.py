from pathlib import Path
import json,gzip,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly,fmpz_poly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3867_generic_axis_M4_data.json.gz').read_bytes()));keys=D['all_monomial_keys'];pos={k:i for i,k in enumerate(keys)};ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',));rows=[]
for s in D['source_polynomials']:
 groups={}
 for m,c in fmpq_mpoly(s,ctx).to_dict().items():
  k=sum(int(m[j])<<(4*j)for j in range(12));groups.setdefault(pos[k],[]).append((int(m[12]),int(c.numerator),int(c.denominator)))
 rows.append(groups)
old=json.loads(Path('work/3872_M4_nonzero_minor.json').read_text());factors=json.loads(Path('work/3878_M4_source_chart_factors.json').read_text())['irreducible_factors'];records=[]
for idx,fc in enumerate(factors):
 chosen=None
 for prime in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
  if fc[-1]%prime==0:continue
  roots=nmod_poly(fc,prime).roots()
  if roots:chosen=(prime,int(roots[0][0]));break
 if chosen is None:records.append({'factor':fc,'status':'NO_LINEAR_ROOT'});continue
 prime,value=chosen;dd=[{k:sum(a*pow(b,-1,prime)*pow(value,e,prime)for e,a,b in cs)%prime for k,cs in row.items()}for row in rows];rr=old['source_indices'];cc=old['monomial_indices'];det=int(nmod_mat([[dd[i].get(j,0)for j in cc]for i in rr],prime).det())
 if not det:
  MM=nmod_mat([[row.get(j,0)for j in range(495)]for row in dd],prime);red,rk=MM.rref()
  if rk==471:
   cc=[next(j for j in range(495)if red[i,j])for i in range(rk)];nn=nmod_mat([[dd[i].get(j,0)for i in range(1170)]for j in cc],prime);rt,rk2=nn.rref();assert rk2==471;rr=[next(j for j in range(1170)if rt[i,j])for i in range(rk2)];det=int(nmod_mat([[dd[i].get(j,0)for j in cc]for i in rr],prime).det());assert det
  else:records.append({'factor':fc,'prime':prime,'root':value,'status':'SAMPLE_RANK_DROP','rank':rk});print('SAMPLE_RANK_DROP',fc,rk,time.monotonic()-st,flush=True);continue
 records.append({'factor':fc,'prime':prime,'root':value,'status':'PROVED_CHAR0_RANK_AT_LEAST471_ON_ALL_CONJUGATE_ROOTS','source_indices':rr,'monomial_indices':cc,'determinant_mod_prime':det})
 if idx%10==0:print('CLOSED_RANK_FACTORS',idx,len(factors),time.monotonic()-st,flush=True)
 Path('work/3879_M4_closed_rank_records.json.gz').write_bytes(gzip.compress(json.dumps({'records':records,'seconds':time.monotonic()-st}).encode(),mtime=0))
print('CLOSED_RANK_PROBES_DONE',len(records),[(r['factor'],r['status'])for r in records if not r['status'].startswith('PROVED')],time.monotonic()-st,flush=True)
