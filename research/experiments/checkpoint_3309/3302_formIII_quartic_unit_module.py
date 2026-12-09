from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'native_original_formIII_quartics','exec'))
import pickle,gzip
sys.path.insert(0,'work')
from importlib import import_module
L,zero,one,decode=import_module('3301_univariate_unit_space').make_space(ctx);codec=import_module('2977_native_polynomial_binary');rows=[L(p)for ix,p in nn['sources']];origins=list(range(len(rows)));scales=[one for r in rows];active={i for i,r in enumerate(rows)if r};basis=[];DAG=[];stage=time.monotonic();reason='unit_pivots_exhausted'
print('FORMIII_QUARTIC_UNIT_MODULE_START',len(active),flush=True)
while active:
 best=None
 for i in active:
  r=rows[i]
  for m,c in r.groups().items():
   if not c.unit():continue
   co=c.p.leading_coefficient();height=max(abs(int(co.numerator)).bit_length(),int(co.denominator).bit_length());cost=(len(r.p)*(1+sum(abs(e)for e in c.powers)),height,i,m)
   if best is None or cost<best[0]:best=(cost,i,m,c)
 if best is None:break
 _,i,mon,c=best;inv=c.inverse_unit();br=rows[i]*inv;assert not(br.coefficient(mon)-one);active.remove(i);basis.append(br);DAG.append({'source':i,'pivot':list(mon),'origin_unit_normalization':(scales[i]*inv).encode()})
 for j in list(active):
  c=rows[j].coefficient(mon)
  if c:
   r=rows[j]-c*br
   if r:
    lc=r.p.leading_coefficient()
    if lc!=1:n=L(ctx.constant(1/lc));r=r*n;scales[j]=scales[j]*n
   rows[j]=r
  if not rows[j]:active.remove(j)
 if len(basis)%25==0:print('FORMIII_QUARTIC_UNIT_PROGRESS',len(basis),len(active),'maxterms',max((len(rows[j].p)for j in active),default=0),time.monotonic()-stage,flush=True)
 if time.monotonic()-stage>110:reason='soft110sec';break
report={'status':'EXACT_QQ_LAMBDA_UNIT_QUARTIC_MODULE_DISCOVERY','parameter_units':['ell','ell-1','ell+1'],'basis_count':len(basis),'DAG':DAG,'active_source_indices':sorted(active),'stop_reason':reason,'source_count':len(rows),'seconds':time.monotonic()-start}
with gzip.open('work/3302_formIII_quartic_unit_module.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for r in basis+rows:pickle.dump((codec.pack_polynomial(r.p),r.powers),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
Path('work/3302_formIII_quartic_unit_module.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print('FORMIII_QUARTIC_UNIT_MODULE_SAVED',len(basis),len(active),reason,time.monotonic()-start,flush=True)
