from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_generic_all_closed'
coords={}
for key,name in [('raw17v8','3231_exact_source83_coordinates.json'),('old679','3237_exact_source62_coordinates.json'),('C21v9','3276_exact_C21v9_coordinates.json')]:
 d=json.loads(Path('work',name).read_text())
 coords[key]={k:d[k]for k in ['old_source_pool_indices','new_projected_record','common_denominator_D','cleared_coordinates']}
frames=[]
specs=[('old679_replace40','3238_frame62_40_target_',[(40,'old679')]),('raw17v8_replace48','3236_frame_48_target_',[(48,'raw17v8')]),('old679_raw17v8_replace40_48','3239_two_source_frame_target_',[(40,'old679'),(48,'raw17v8')]),('raw17v8_replace39','3244_frame83_39_target_',[(39,'raw17v8')]),('C21v9_replace48','3278_frameC21v9_48_target_',[(48,'C21v9')])]
for key,prefix,replacements in specs:
 flat=[]
 for j in range(5):
  d=json.loads(Path('work',prefix+str(j)+'.json').read_text())
  flat.append({k:d[k]for k in ['target','common_denominator_D','nonunit_multiplier_H','cleared_weights']})
 frames.append({'key':key,'replacements':replacements,'flat_identities':flat})
source=json.loads(Path('work/3269_project_one_new_C21_block.json').read_text())['source_C_record']
param=json.loads(Path('work/3257_exact_frame_pair_resultants.json').read_text())
factors={}
for pair in param['pairs']:
 keys=['F','Q']if pair['pair']=='F_Q'else['G','R']
 for k,p in zip(keys,[pair['first'],pair['second']]):factors[k]=p
proof={'coordinate_identities':coords,'source_C21_record':source,'frames':frames,'parameter_factors':factors}
wp=Path('research_inputs',slug+'_witnesses.json.gz')
with gzip.open(wp,'wt')as st:json.dump(proof,st)
literal={'scope':'Original second-form AS candidates at every closed point of R=QQ[xi±,eta±,D^-1,L^-1,C^-1], with no model-plane hypotheses. All are the two proved B models per fixed projection/scalar sign. All former finite generic-R gaps resolved. Other original parameter charts and global AS4 are not claimed complete here.'}
pairs={'finite_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_finite_complement.py','finite_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_finite_complement.json','finite_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_finite_complement_certificate.json','finite_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_FINITE_COMPLEMENT.tex','colon_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49.json','colon_witness':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49_witnesses.json.gz','colon_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_SECOND_SATURATION_49.tex','recognition_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_five_plane_all_closed_certificate.json','recognition_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_FIVE_PLANE_ALL_CLOSED.tex','witness_bundle':str(wp),'arithmetic_helper':'code/exact_DLC_parameter_polynomial.py'}
for k,p in pairs.items():literal[k]=p;literal[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(literal,indent=2)+'\n')
prefix=Path('work/3280_fresh_C21v9_from_original.py').read_text()
body=prefix[prefix.index("f=ns['f'];"):prefix.index("report={'status':")]
body=body.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49.json')","(ROOT/literal['colon_input'])").replace("gzip.open(lit['witness_bundle']","gzip.open(ROOT/literal['colon_witness']")
body=body.replace("json.loads(Path('work/3269_project_one_new_C21_block.json').read_text())['source_C_record']","proof['source_C21_record']")
body=body.replace("json.loads(Path('work/3276_exact_C21v9_coordinates.json').read_text())['new_projected_record']","proof['coordinate_identities']['C21v9']['new_projected_record']")
body=body.replace("json.loads(Path('work/3237_exact_source62_coordinates.json').read_text())['new_projected_record']","proof['coordinate_identities']['old679']['new_projected_record']")
header='''"""All closed generic-R AS recognition from original necessary equations.

Fresh original replay, restricted additional cubic derivation, exact source
coordinates and scalar changes of frame, then a polynomial resultant cover.
No CAS, finite-field inference, scratch input or extra plane hypotheses.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly,fmpq
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG='''+repr(slug)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['finite_verifier','finite_input','finite_certificate','finite_proof','colon_input','colon_witness','colon_proof','recognition_certificate','recognition_proof','witness_bundle','arithmetic_helper']:
 assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['recognition_certificate']).read_text())['status']=='PASS_ALL_CLOSED_FIVE_PLANE_RECOGNITION_AND_H24_OPEN_AS_CLASSIFICATION'
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:proof=json.load(st)
cp=ROOT/literal['finite_certificate'];previous=cp.read_bytes()
try:ns=runpy.run_path(str(ROOT/literal['finite_verifier']))
finally:cp.write_bytes(previous)
'''
Path('code','verify_'+slug+'.py').write_text(header+body+Path('work/3283_generic_all_closed_tail.py').read_text())
print('BUILT_GENERIC_ALL_CLOSED_INPUT_AND_VERIFIER')
