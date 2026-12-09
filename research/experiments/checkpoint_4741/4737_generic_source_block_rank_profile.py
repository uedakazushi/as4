from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly,nmod_mat
st=time.monotonic();p=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.py');source=p.read_text().split('P=pf')[0];ns={'__file__':str(p.resolve())};exec(compile(source,'fresh_original_source_block_profile','exec'),ns);ctx=ns['ctx'];v=ns['v'];pf=ns['pf'];quad=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));Q=[fmpq_mpoly(s,ctx) for s in quad['known_six_quadrics']+[r['quadric'] for r in quad['records']]+[quad['reflected_quadric']]];F=[pf(ix) for ix in itertools.combinations(range(12),8)];prime=1000000007;at=[2,3,7];powers=[[pow(a,e,prime) for e in range(32)] for a in at]
def evalp(poly):
 d={}
 for ex,c in poly.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  for j in range(3):co=co*powers[j][ex[12+j]]%prime
  d[ex[:12]]=(d.get(ex[:12],0)+co)%prime
 return {e:c for e,c in d.items() if c}
q=list(map(evalp,Q));f=list(map(evalp,F));records={}
for degree in [3,4]:
 words=list(itertools.combinations_with_replacement(range(12),degree));mons=[tuple(w.count(j) for j in range(12)) for w in words];shifts=list(itertools.combinations_with_replacement(range(12),degree-2));rows=[]
 for poly in q:
  for w in shifts:
   d={}
   for ex,c in poly.items():ee=list(ex)
   for ex,c in poly.items():
    ee=list(ex)
    for j in w:ee[j]+=1
    d[tuple(ee)]=c
   rows.append(d)
 M=nmod_mat([[r.get(ex,0) for ex in mons] for r in rows],prime);rq=int(M.rank());r={'degree':degree,'Q_multiple_columns':len(rows),'monomial_rows':len(mons),'Q_rank_GF_only':rq,'Q_source_syzygy_dimension_GF_only':len(rows)-rq}
 if degree==4:
  PF=nmod_mat([[r.get(ex,0) for ex in mons] for r in f],prime);r['Pf495_rank_GF_only']=int(PF.rank());ALL=nmod_mat([[r.get(ex,0) for ex in mons] for r in rows+f],prime);r['full_source_rank_GF_only']=int(ALL.rank());r['Pf_mod_Q_rank_GF_only']=r['full_source_rank_GF_only']-rq
 records[degree]=r;print('GF_SOURCE_BLOCK_RANK_PROFILE_NOT_QQ_UPPER_PROOF',r,time.monotonic()-st,flush=True)
report={'status':'FINITE_FIELD_BLOCK_PROFILE_ONLY_NOT_CHARACTERISTIC_ZERO_UPPER','prime':prime,'parameter_point':at,'records':records,'seconds':time.monotonic()-st};Path('work/4737_source_block_rank_profile.json').write_text(json.dumps(report,indent=2)+'\n')
