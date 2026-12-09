from pathlib import Path
p=Path('work/3074_Lcurve_small_field_input.py').read_text();exec(compile(p[:p.index('mons=sorted')],'Lcurve621_full_trace_setup','exec'))
import sys
sys.set_int_max_str_digits(0)
X=g[-2];S=g[11];P=Laurent(transform_polynomial(nn['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-X)*g[9]+2*(2*X-1)*S,g[4]-g[10]+2*g[9]+(2*X-1)*S,g[7]-g[10]-2*g[9]-3*X*S,g[8]-(X-3)*g[9]+(X+2)*S,g[9]+(X-1)*S];targets=[]
for k,f in enumerate(forms):
 row=P*Laurent(f);trace=[]
 for j,pv in enumerate(pivots):
  co=evaluate(row,pv)
  if co:row=row-co*basis[j];trace.append([j,co.encode()])
 assert not(row-rs[k]);targets.append({'form':str(f),'reductions':trace,'units':[row.x,row.e,list(row.loc)]});print('L_TARGET_TRACE',k,len(trace),time.monotonic()-start,flush=True)
by_source={r['source']:r for r in pending};covers=[]
for name,polyfile,weightfile in [('first','work/3074_Lcurve_small_field_selected.binary.gz','work/3075_Lcurve_fraction_free_weights.binary.gz'),('second','work/3078_Lcurve_small_field_selected.binary.gz','work/3079_Lcurve_fraction_free_weights.binary.gz'),('patched','work/3084_Lcurve_patched_field_selected.binary.gz','work/3085_Lcurve_fraction_free_weights.binary.gz')]:
 with gzip.open(polyfile,'rb')as st:meta=pickle.load(st)
 if name!='patched':
  rows=[]
  for i,sid in enumerate(meta['selected_raw_source_ids']):
   r=by_source[sid];rows.append({'kind':'direct','source':sid,'reductions':r['reductions'],'units':[r['row'].x,r['row'].e,list(r['row'].loc)],'integer_denominator':meta['source_integer_denominators'][i]})
 else:rows=[{'kind':'sum_polynomial_representatives',**r}for r in meta['source_combinations']]
 with gzip.open(weightfile,'rb')as st:
  pickle.load(st);weights=[pickle.load(st)for k in range(6)];assert pickle.load(st)['exact_fraction_free_solve']
 covers.append({'name':name,'rows':rows,'target_integer_denominators':meta['target_integer_denominators'],'rational_weights':weights})
child=json.loads(Path('work/3080_Lcurve_univariate_unit_module.json').read_text());relations=json.loads(Path('work/3081_Lcurve_six_plane_residual_kernel.json').read_text())['relations'];model=json.loads(Path('work/3087_Lcurve_model_matching.json').read_text());assert model['status'].startswith('PASS')
w={'scope':'Original Lcurve eta=xi-1 onxi*(xi-1)*(xi-2)units; six necessaryplanes bythreecoveridentities, restrictedmodelpoint matchedtoglobalASfamily. Wholecurveaxesuseexistingtheorems.','source_descriptors':descriptors,'basis_DAG':later['basis_DAG'][:621],'targets':targets,'covers':covers,'restricted_stage':{'source_descriptors':child['source_descriptors'],'basis_DAG':child['basis_DAG'],'linear_relations':relations},'model_coordinates':model['canonical_coordinates']}
out=Path('work/3088_Lcurve_witness.json.gz')
with gzip.open(out,'wt',compresslevel=6)as st:json.dump(w,st)
print('LCURVE_WITNESS_PREPARED',len(w['basis_DAG']),out.stat().st_size,time.monotonic()-start,flush=True)
