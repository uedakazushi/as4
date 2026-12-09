from pathlib import Path
exec(compile(Path('work/3331_formIII_parity_quartic_module_CAS.py').read_text().split('env=os.environ.copy()')[0],'exact_QQ_primitive_source_contents','exec'))
from flint import fmpq_poly
X=fmpq_poly([0,1]);records=[]
for i,p in enumerate(pf):
 co={}
 for m,c in p.to_dict().items():co.setdefault(m[:12],{})[int(m[-1])]=c
 h=fmpq_poly([])
 for dd in co.values():h=h.gcd(fmpq_poly([dd.get(k,0)for k in range(max(dd)+1)]))
 hh=h;ex=[]
 for F,at in [(X,0),(X-1,1),(X+1,-1)]:
  k=0
  while hh.degree()>0 and hh(at)==0:q,r=divmod(hh,F);assert not r;hh=q;k+=1
  ex.append(k)
 records.append({'index':i,'content':str(h),'lambda_zero_plus_minus_one_exponents':ex,'remaining_degree':int(hh.degree()),'unit_after_inverting_lambda_and_pm_one':hh.degree()==0})
rec={'status':'EXACT_QQ_PFAFFIAN_CONTENT_FACTORS_CHECKED_NOT_NECESSITY_EXHAUSTION','all495_contents_units_on_declared_open':all(r['unit_after_inverting_lambda_and_pm_one']for r in records),'nonunit_indices':[r['index']for r in records if not r['unit_after_inverting_lambda_and_pm_one']],'sources':records,'seconds':time.monotonic()-st};Path('work/3337_formIII_primitive_Pf_contents.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('SOURCE_CONTENTS',rec['all495_contents_units_on_declared_open'],rec['nonunit_indices'],rec['seconds'],flush=True)
