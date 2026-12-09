from pathlib import Path
import json,gzip,sys,time,itertools
from flint import fmpq,fmpq_poly,nmod_mat
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();m=build_double_cubic_point_model('.');src=m['normalized_sources'];cols=json.load(gzip.open('work/5670_double_point_witnesses/tau9.json.gz','rt'))['selected_source_columns'];missing=[j for j in range(1665)if j not in cols];mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});wh={ex:i for i,ex in enumerate(mons)}
def vector(q):
 d={}
 for ex,c in q.to_dict().items():d.setdefault(wh[ex[:12]],{})[ex[12]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in d.items()}
sv=[vector(src[k])for k in cols];old=json.load(open('work/5749_large_denominator_positive_rank.json'))['records'];bad=[r for r in old if r['degree']in [12,74]or r['primitive_integer_coefficients']==['65','7']];records=[]
for method in ['ones','index','alternating']:
 weights=[(1 if method=='ones'else j+1 if method=='index'else(-1)**j)if j in missing else 0 for j in range(1665)];q=sum((src[j]*c for j,c in enumerate(weights)if c),m['tc'].constant(0));qv=vector(q);success=True;rr=[]
 for f in bad:
  at=f['attempts'][0]['tau_root'];prime=f['attempts'][0]['prime']
  def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  rows=[]
  for v in sv+[qv]:
   row=[0]*1365
   for i,p in v.items():row[i]=sum(md(c)*pow(at,j,prime)for j,c in enumerate(p.coeffs()))%prime
   rows.append(row)
  rank=nmod_mat(rows,prime).rank();rr.append({'factor_index':f['factor_index'],'prime':prime,'tau_root':at,'augmented_source_rank':rank});success=success and rank==1128;print('EXTRA_SOURCE_COLUMN_PROFILE',method,rr[-1],time.monotonic()-st,flush=True)
 records.append({'method':method,'all_three_bad_factors_restored':success,'ranks':rr})
 if success:
  Path('work/5751_extra_source_column.json').write_text(json.dumps({'status':'FINITE_FIELD_POSITIVE_RANK_DISCOVERY_NOT_GENERIC_COLUMN_MEMBERSHIP','method':method,'combination_weights':weights,'q_polynomial':str(q),'records':records,'seconds':time.monotonic()-st},indent=2)+'\n');break
else:Path('work/5751_extra_source_column_failure.json').write_text(json.dumps(records,indent=2)+'\n')
