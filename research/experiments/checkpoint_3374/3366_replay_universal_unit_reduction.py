from pathlib import Path
import json,gzip,time,sys,hashlib
from flint import fmpq_poly,fmpq
exec(compile(Path('work/3303_univariate_coefficient_RF.py').read_text(),'exact_QQ_univariate_functions','exec'))
st=time.monotonic();d=json.loads(gzip.decompress(Path('work/3362_formIII_universal_Pf_syzygies.json.gz').read_bytes()));meta=json.loads(Path('work/3363_formIII_universal_unit_Markowitz.json').read_text());saved=json.loads(gzip.decompress(Path('work/3363_formIII_universal_unit_Markowitz_basis.json.gz').read_bytes()));assert not meta['common_numerator_divisions'];original=[r for r in d['rows']if r['parity']==1];rows={i:{int(k):RF(fmpq_poly([fmpq(c)for c in co]))for k,co in r['weights'].items()}for i,r in enumerate(original)};where={}
for i,row in rows.items():
 for k in row:where.setdefault(k,set()).add(i)
count=0
for step,bs in zip(meta['steps'],saved['basis_relations']):
 i,k=step['original_row'],step['source_key'];assert(i,k)==(bs['original_row'],bs['source_key']);row=rows.pop(i);p=row[k];expected=decode(step['pivot']);assert p.n==expected.n and p.d==expected.d;assert p.unit()and RF(p.d).unit();inv=p.invunit();norm={kk:v.mul(inv)for kk,v in row.items()};expected_row={int(kk):decode(v)for kk,v in bs['weights'].items()};assert norm.keys()==expected_row.keys()
 for kk,v in norm.items():assert v.n==expected_row[kk].n and v.d==expected_row[kk].d and RF(v.d).unit()
 for kk in norm:where[kk].remove(i)
 affected=list(where[k])
 for j in affected:
  r=rows[j];c=r[k]
  for kk,v in norm.items():
   old=r.get(kk,ZERO);new=old.add(c.mul(v),minus=True)
   if new:
    r[kk]=new
    if not old:where.setdefault(kk,set()).add(j)
   elif old:del r[kk];where[kk].remove(j)
  assert k not in r
 count+=1
 if count%250==0:print('EXACT_R_UNIT_DAG_REPLAY',count,time.monotonic()-st,flush=True)
assert count==1290 and not rows;assert len(set(meta['eliminated_source_keys']))==1290;assert len(meta['remaining_source_keys'])==1665;rec={'status':'PASS_ALL1290_EXACT_R_UNIT_SOURCE_REDUCTION_STEPS_REPLAYED','initial_native_universal_identity_count':d['full_native_QQ_identities'],'exact_basis_relations_replayed':count,'remaining_even_source_count':1665,'all_pivot_numerators_and_denominators_units_on_lambda_pm_one_open':True,'all_stored_row_relations_matched_exactly':True,'common_nonunit_divisions':0,'input_sha256':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in ['work/3362_formIII_universal_Pf_syzygies.json.gz','work/3363_formIII_universal_unit_Markowitz.json','work/3363_formIII_universal_unit_Markowitz_basis.json.gz']},'seconds':time.monotonic()-st};Path('work/3366_replay_universal_unit_reduction.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('FULL_EXACT_SOURCE_REDUCTION_REPLAY_PASS',count,time.monotonic()-st,flush=True)
