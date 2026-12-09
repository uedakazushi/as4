from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_five_plane_all_closed'
lines=[]
for name in ['xi2','xi14over13','xi_equals_eta']:
 with gzip.open('work/3220_'+name+'_inputs.json.gz','rt')as st:inputs=json.load(st)
 identities=[]
 for j in range(2):
  d=json.loads(Path('work/3221_'+name+'_target_'+str(j)+'_flat_identity.json').read_text());identities.append({k:d[k]for k in ['target','common_denominator_D','nonunit_multiplier_H','cleared_weights','source_indices']})
 lines.append({'line':name,'input':inputs,'identities':identities})
w={'line_cases':lines,'point_cases':[json.loads(Path('work/3223_'+name+'_identities.json').read_text())for name in ['p2','p14over13']]}
p=Path('research_inputs',slug+'_witnesses.json.gz')
with gzip.open(p,'wt')as st:json.dump(w,st,indent=2)
lit={'scope':'Five basic model planes are hypotheses on all of R=QQ[xi±,eta±,D^-1,L^-1,C^-1], PS nonzero. The remaining two planes and two known AS models follow at every closed parameter. Corollary: unconditional original AS classification on H24=F12G12 nonzero. H24 zeros and global AS4 classification remain open.','model_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition.py','model_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition.json','model_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition_certificate.json','generic_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete.py','generic_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete.json','generic_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete_certificate.json','generic_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_GENERIC_OPEN_COMPLETE.tex','previous_flat_witness':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete_flat_witnesses.json.gz','witness_bundle':str(p),'arithmetic_helper':'code/exact_DLC_parameter_polynomial.py'}
for k in list(lit):
 if k!='scope':lit[k+'_sha256']=hashlib.sha256(Path(lit[k]).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(lit,ensure_ascii=False,indent=2)+'\n');print('FIVE_PLANE_CLOSED_INPUT',p.stat().st_size)
