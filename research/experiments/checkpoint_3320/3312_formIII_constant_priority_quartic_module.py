from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'native_original_formIII_quartic_coefficients','exec'))
import gzip
sys.path.insert(0,'work')
from importlib import import_module
helper=import_module('3303_univariate_coefficient_RF');RF=helper.RF;zero=helper.ZERO;one=helper.ONE;rows=[helper.polynomial_coefficients(p)for ix,p in nn['sources']];active={i for i,r in enumerate(rows)if r};basis=[];DAG=[];stage=time.monotonic();reason='unit_pivots_exhausted';print('FORMIII_QUARTIC_COEFFICIENT_UNIT_START',len(active),sum(len(r)for r in rows),time.monotonic()-start,flush=True)
while active:
 best=None
 for i in active:
  row=rows[i];rowdeg=max(a.n.degree()+a.d.degree()for a in row.values())
  for m,c in row.items():
   if not c.unit():continue
   lc=c.n.leading_coefficient();height=max(abs(int(lc.numerator)).bit_length(),int(lc.denominator).bit_length());cost=(c.n.degree()+c.d.degree(),height,rowdeg,len(row),i,m)
   if best is None or cost<best[0]:best=(cost,i,m,c)
 if best is None:break
 _,i,mon,c=best;inv=c.invunit();br={m:v.mul(inv)for m,v in rows[i].items()};assert not br[mon].add(one,True);active.remove(i);basis.append(br);DAG.append({'source':i,'pivot':list(mon),'origin_unit_normalization':inv.record()})
 for j in list(active):
  row=rows[j];co=row.get(mon,zero)
  if not co:continue
  for m,v in br.items():
   a=row.get(m,zero).add(co.mul(v),True)
   if a:row[m]=a
   else:row.pop(m,None)
  if not row:active.remove(j)
 if len(basis)%25==0:print('FORMIII_COEFFICIENT_UNIT_PROGRESS',len(basis),len(active),'maxsupport',max((len(rows[j])for j in active),default=0),time.monotonic()-stage,flush=True)
 if time.monotonic()-stage>110:reason='soft110sec';break
report={'status':'EXACT_QQ_LAMBDA_COEFFICIENT_UNIT_QUARTIC_MODULE_DISCOVERY','parameter_units':['ell','ell-1','ell+1'],'basis_count':len(basis),'DAG':DAG,'active_source_indices':sorted(active),'stop_reason':reason,'source_count':len(rows),'seconds':time.monotonic()-start}
def enc(row):return [[list(m),v.record()]for m,v in row.items()]
with gzip.open('work/3312_formIII_constant_priority_quartic_module.json.gz','wt')as st:json.dump({'metadata':report,'basis':[enc(row)for row in basis],'active_rows':{str(i):enc(rows[i])for i in active}},st)
Path('work/3312_formIII_constant_priority_quartic_module_metadata.json').write_text(json.dumps(report,indent=2)+'\n');print('FORMIII_COEFFICIENT_MODULE_SAVED',len(basis),len(active),reason,time.monotonic()-start,flush=True)
