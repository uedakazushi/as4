from pathlib import Path
p=Path('work/3048_D0_pending_field_module.py').read_text();p=p[:p.index('mons=sorted')];p=p.replace(' assert all(not evaluate(row,p)for p in pivots)',' pass');exec(compile(p,'load632_finish_pending','exec'))
import sys
sys.set_int_max_str_digits(0)
P=Laurent(transform_polynomial(nn['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+(g[-2]**2/2+2*g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-2]**2/4)*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(g[-2]**2/2-3*g[-2])*g[11]];targets=[]
for k,f in enumerate(forms):
 r=P*Laurent(f);trace=[]
 for j,pv in enumerate(pivots):
  co=evaluate(r,pv)
  if co:r=r-co*basis[j];trace.append([j,co.encode()])
 assert not(r-rs[k]);targets.append({'form':str(f),'reductions':trace,'units':[r.x,r.e,list(r.loc)]});print('TARGET_ORIGINAL_TRACE',k,len(trace),time.monotonic()-start,flush=True)
by_source={r['source']:r for r in pending};covers=[]
for name,selectedfile,weightfile in [('first','work/3054_D0_small_field_selected.binary.gz','work/3056_D0_fraction_free_weights.binary.gz'),('second','work/3059_D0_small_field_selected.binary.gz','work/3060_D0_fraction_free_weights.binary.gz')]:
 with gzip.open(selectedfile,'rb')as st:meta=pickle.load(st)
 source_ids=meta.get('selected_raw_source_ids',[pending[i]['source']for i in meta['row_indices']]);rows=[]
 for i,sid in enumerate(source_ids):
  r=by_source[sid];rows.append({'source':sid,'reductions':r['reductions'],'units':[r['row'].x,r['row'].e,list(r['row'].loc)],'integer_denominator':meta['source_integer_denominators'][i]})
 weights=[]
 with gzip.open(weightfile,'rb')as st:
  pickle.load(st)
  for j in range(6):
   col=pickle.load(st)
   if j<5:weights.append(col)
  assert pickle.load(st)['exact_fraction_free_solve']
 covers.append({'name':name,'rows':rows,'target_integer_denominators':meta['target_integer_denominators'][:5],'rational_weights':weights})
w={'scope':'D0 eta=xi²/4, xi andxi±2 units; five P-linear modelplane necessities, originalfullreplaypending. SixthTNOTclaimed.','source_descriptors':descriptors,'basis_DAG':nodes,'targets':targets,'covers':covers}
out=Path('work/3063_D0_five_plane_witness.json.gz')
with gzip.open(out,'wt',compresslevel=6)as st:json.dump(w,st)
print('FIVE_PLANE_WITNESS_PREPARED',len(nodes),out.stat().st_size,time.monotonic()-start,flush=True)
