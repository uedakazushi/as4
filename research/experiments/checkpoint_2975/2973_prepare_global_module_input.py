from pathlib import Path
import json,hashlib,gzip
slug='scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules'
zero=json.loads(Path('work/2954_fast_laurent_unit_gaussian.json').read_text());remaining=json.loads(Path('work/2956_complete_zero_Pf_source_span.json').read_text());cubic=json.loads(Path('work/2960_cubic_module.json').read_text());rankone=json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text());scalar=json.loads(Path('work/2963_compress_cubic_coefficient_ideal.json').read_text());functional=json.loads(Path('work/2965_primitive_cubic_coefficient_ideal.json').read_text())
cubic=json.loads(json.dumps(cubic));repairs=[]
for j,node in enumerate(cubic['basis_DAG']):
 if node.get('origin')!='verified_Bezout_column_unit':continue
 for part in node['pending_source_combinations']:
  old=part['source_reductions'];clean=[rec for rec in old if rec[0]<j]
  if len(clean)!=len(old):repairs.append({'basis_node':j,'source':part['source'],'later_references_removed':len(old)-len(clean)})
  part['source_reductions']=clean
with gzip.open('work/2960_cubic_cache.json.gz','rt')as stream:expected_cache=json.load(stream)
bundle={'zero_module':{k:zero[k]for k in ['source_common_eta_power','source_normalizations','basis_pivots','basis_DAG','necessary_equations']},'remaining4_sources':remaining['remaining4source_memberships'],'cubic15_module':{k:cubic[k]for k in ['pivots','basis_DAG']},'rank_one_completion':{k:rankone[k]for k in ['primitive_row','factorization_witnesses']},'scalar_Bezout':scalar['compressed_additional_rows'][0],'expected_cubic15_rows':expected_cache['basis'],'creation_trace_recovery':{'reason':'Pending reduction lists were aliased and grew after a Bezout row was created. The creation prefix consists exactly of indices smaller than that basis node. Every recovered row is independently checked against the recorded actual basis polynomial.','repairs':repairs},'functional_Bezout':{'monomials':functional['compact_coefficient_monomials'],'unit':functional['compressed_additional_rows'][0]}}
stream=Path('research_inputs/'+slug+'_witnesses.json.gz')
with gzip.open(stream,'wt',compresslevel=6)as f:json.dump(bundle,f)
source=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.json');literal={'scope':'All-parameter exact original Pfaffian coefficient row modules over Q[xi^+-1,eta^+-1]: zero restriction free464, full free480, restriction kernel=S times free16 cubic module. No candidate completeness assertion.','proved_cubic_input':str(source),'proved_cubic_input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'witness_bundle':str(stream),'witness_bundle_sha256':hashlib.sha256(stream.read_bytes()).hexdigest(),'coefficient_ring':'Q[xi,eta,(xi*eta)^-1]','only_inverted_parameters':['xi','eta'],'expected_zero_module_rank':464,'expected_cubic_kernel_rank':16,'expected_full_module_rank':480}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(literal,indent=2)+'\n');print('GLOBAL_MODULE_INPUT_WRITTEN',stream.stat().st_size)
