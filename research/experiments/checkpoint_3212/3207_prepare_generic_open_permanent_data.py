from pathlib import Path
import json,gzip,shutil,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete';projection=Path('research_inputs',slug+'_projection_witness.json.gz');shutil.copy2('work/3195_portable_generic_prefix_and_projection_witness.json.gz',projection)
def flat(path):
 d=json.loads(Path(path).read_text());return {k:d[k]for k in ['target','common_denominator_D','nonunit_multiplier_H','cleared_weights','source_indices']}
with gzip.open('work/3203_conditional5_input_witness.json.gz','rt')as st:conditional=json.load(st)
w={'global_flat_identities':[flat('work/3200_target_'+str(j)+'_flat_identity.json')for j in range(5)],'conditional_input':conditional,'conditional_flat_identities':[flat('work/3204_target_'+str(j)+'_flat_identity.json')for j in range(2)],'combined_parameter_H':json.loads(Path('work/3205_combined_generic_parameter_H_factors.json').read_text())}
bundle=Path('research_inputs',slug+'_flat_witnesses.json.gz')
with gzip.open(bundle,'wt')as st:json.dump(w,st,indent=2)
lit={'scope':'All original AS targets at xi*eta*D*L*C*H nonzero, H explicit squarefree degree27. No model-plane hypotheses; H zeros and global AS4 coverage remain open.','model_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition.py','model_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition.json','model_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition_certificate.json','model_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_GENERIC_SEVEN_PLANE_RECOGNITION.tex','zero_chart_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_u11zero_complete_certificate.json','zero_chart_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_GLOBAL_U11ZERO_COMPLETE.tex','AS_P_necessity_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_BASE_COMPLETE.tex','projection_witness':str(projection),'flat_witness':str(bundle),'arithmetic_helper':'code/exact_DLC_parameter_polynomial.py'}
for k in list(lit):
 if k!='scope':lit[k+'_sha256']=hashlib.sha256(Path(lit[k]).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(lit,ensure_ascii=False,indent=2)+'\n');print('GENERIC_OPEN_PERMANENT_INPUTS',projection.stat().st_size,bundle.stat().st_size)
