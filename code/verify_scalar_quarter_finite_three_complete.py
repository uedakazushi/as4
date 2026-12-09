"""Inventory all 31 finite-length-three projections and their completed proofs."""
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
models=[]
for filename in('scalar_quarter_finite_three_complement_kernels.json','scalar_quarter_finite_three_containing_kernels.json'):models+=json.loads((ROOT/'research_inputs'/filename).read_text())
mapping={'simple3_lambda1':'simple_lambda1_complete','simple3_lambda2':'simple_lambda2_complete','simple3_lambda3':'simple_lambda3_complete','double3_lambda100':'double_lambda100_complete','double3_lambda001':'double_lambda001_complete','double3_lambda101':'double_lambda101_excluded','double3_lambda010':'double_lambda010_complete','double3_lambda110':'double_lambda110_excluded','simple3_flag_axis_eps1':'simple_flag_axis_excluded','simple3_flag_edge_eps0':'simple_edge0_complete','simple3_flag_edge_eps1':'simple_edge1_complete','simple3_flag_full':'simple_full_flag_complete','double3_flag_b_eps0':'double_flag_b0_complete','double3_flag_b_eps1':'double_flag_b1_complete','double3_flag_bc':'double_flag_bc_excluded','double3_flag_a_eps0':'double_square_flags_excluded','double3_flag_a_eps1':'double_flag_a1_excluded','double3_flag_c':'double_square_flags_excluded','double3_flag_ac_eps0':'square_front_exclusions','double3_flag_ac_eps1':'square_front_exclusions'}
geometry=json.loads((ROOT/'certificates/scalar_quarter_finite_three_projection_geometry_certificate.json').read_text());assert geometry['status']=='PASS'
assert len(models)==31 and{m['name']for m in models}=={m['name']for m in geometry['projection_models']}
rows=[];hashes={};mismatches=[]
def audit(value):
 if isinstance(value,dict):
  if isinstance(value.get('script'),str)and'script_sha256'in value:
   path=ROOT/value['script'];expected=value['script_sha256'];actual=hashlib.sha256(path.read_bytes()).hexdigest();hashes[value['script']]=actual
   if actual!=expected:mismatches.append({'script':value['script'],'expected':expected,'actual':actual})
  for child in value.values():audit(child)
 elif isinstance(value,list):
  for child in value:audit(child)
for model in models:
 name=model['name'];key=mapping.get(name)
 if key is None:
  if name.startswith('curv3'):key='curvilinear_complete'
  elif name.startswith('fat3'):key='squarezero_complete'
  else:raise AssertionError(name)
 path=ROOT/'certificates'/('scalar_quarter_finite_three_'+key+'_certificate.json');record=json.loads(path.read_text());assert record['status']=='PASS',name;audit(record)
 empty=name.startswith(('curv3','fat3'))or'excluded'in key or key=='square_front_exclusions'
 rows.append({'model':name,'status':'excluded'if empty else'classified_nonempty','certificate':str(path.relative_to(ROOT)),'certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'scope':record['scope']})
assert sum(r['status']=='excluded'for r in rows)==20
hash_report={'checked_unique_CAS_scripts':len(hashes),'mismatches':mismatches};(ROOT/'work/1635_finite_three_active_CAS_hash_audit.json').write_text(json.dumps(hash_report,indent=2)+'\n');assert not mismatches,hash_report
report={'status':'PASS','projection_count':31,'classified_projection_count':31,'excluded_projections':20,'nonempty_classified_projections':11,'scope':'ScalarNakayama+/-iI,zeroactualcommutators,finiteplanarlength-threecommutativebase. Each row refers to a complete fixed-projection proof, including all values and iso/Aut.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','active_CAS_hash_audit':hash_report,'projections':rows,'limitations':['Independent mathematical audit andnoveltysearchpending.','Lowlength,emptyandpositive-dimensionalbase/globalAS4classificationremainopen.']}
(ROOT/'research/finite_three_classification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');(ROOT/'certificates/scalar_quarter_finite_three_complete_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:all31finite-threeprojectionsclassified;20empty/11nonempty;activeCASbytehasheschecked',flush=True)
