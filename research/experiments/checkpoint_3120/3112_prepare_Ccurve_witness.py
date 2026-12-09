from pathlib import Path
import json,gzip,pickle,sys
sys.set_int_max_str_digits(0)
head=json.loads(Path('work/3095_Ccurve_univariate_unit_module.json').read_text())
with gzip.open('work/3096_Ccurve_small_field_selected.binary.gz','rb')as st:first=pickle.load(st)
with gzip.open('work/3108_Ccurve_sparse_field_selected.binary.gz','rb')as st:second=pickle.load(st)
pool=second['integer_source_pool']
def key(r):return ('basis',r['basis_source'])if r.get('basis_source')is not None else('source',r['source'])
indices={key(r):i for i,r in enumerate(pool)};assert len(indices)==len(pool)==68;first_indices=[]
for rec in first['selected_sources']:
 i=indices[key(rec)];old=pool[i];assert rec['reductions']==old['reductions']and rec['units']==old['units']and rec['integer_denominator']==old['integer_denominator'];first_indices.append(i)
assert first['target_records']==second['target_records']and first['target_integer_denominators']==second['target_integer_denominators']
covers=[]
for name,path in [('first','work/3100_Ccurve_fraction_free_weights.binary.gz'),('sparse','work/3109_Ccurve_fraction_free_weights.binary.gz')]:
 with gzip.open(path,'rb')as st:
  pickle.load(st);weights=[pickle.load(st)for k in range(6)];assert pickle.load(st)['exact_fraction_free_solve']
 rec={'name':name,'rational_weights':weights}
 if name=='first':rec.update(kind='unclean_pool_subset',indices=first_indices)
 else:rec.update(kind='clean_pool_sums',combinations=second['sparse_row_combinations'])
 covers.append(rec)
child=json.loads(Path('work/3101_Ccurve_univariate_unit_module.json').read_text());rels=json.loads(Path('work/3102_Ccurve_six_plane_residual_kernel.json').read_text())['relations'];model=json.loads(Path('work/3106_Ccurve_model_matching.json').read_text());assert model['status'].startswith('PASS')
w={'scope':'Original Ccurve eta=(2xi-1)(xi+1)/9 onxi*(2xi-1)*(xi+1)*(xi-2)units; finite sixplane necessity and full model matching certificates, original replaypending.','parameter_units':['xi','2xi-1','xi+1','xi-2'],'all_three_localization_slots_are_real':True,'projection_prefix':616,'source_descriptors':head['source_descriptors'],'basis_DAG':head['basis_DAG'],'residual_pool':pool,'targets':first['target_records'],'target_integer_denominators':first['target_integer_denominators'],'covers':covers,'restricted_stage':{'source_descriptors':child['source_descriptors'],'basis_DAG':child['basis_DAG'],'linear_relations':rels},'model_coordinates':model['canonical_coordinates']};assert len(w['basis_DAG'])==617
with gzip.open('work/3112_Ccurve_witness.json.gz','wt',compresslevel=6)as st:json.dump(w,st)
print('CCURVE_FINITE_WITNESS_PREPARED',Path('work/3112_Ccurve_witness.json.gz').stat().st_size)
