from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition'
w={'generic':json.loads(Path('work/3156_conditional7_cleared_identities.json').read_text()),'old_cubic_rows':json.loads(Path('work/2979_source_description.json').read_text())['compressed_cubic_rows'],'model':json.loads(Path('work/2887_reduced_B_model.json').read_text())['coordinates'],'curve_data':[json.loads(p.read_text())for p in sorted(Path('work').glob('3164_*_identities.json'))],'finite_data':[json.loads(p.read_text())for p in sorted(Path('work').glob('3166_*_identities.json'))]}
p=Path('research_inputs')/(slug+'_witnesses.json.gz')
with gzip.open(p,'wt')as stream:json.dump(w,stream,indent=2)
old=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction.json').read_text())
keys=['strict_cubic_verifier','strict_cubic_input','quartic_bundle'];lit={k:old[k]for k in keys};lit.update(scope='Conditional on seven explicit model-plane equations; xi*eta*D*L*C and S and P nonzero. Full closed-point recognition, known AS models and isomorphism classification. Necessity of the seven equations for all original candidates is NOT asserted.',witness_bundle=str(p),arithmetic_helper='code/exact_DLC_parameter_polynomial.py',family_input=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers.json').read_text())['family_input'],cubic_input='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.json',proved_AS_dependency='certificates/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS_certificate.json',proved_moduli_dependency='certificates/scalar_quarter_two_point_balanced_nondeg_form_II_canonical_moduli_certificate.json')
for k in list(lit):
 if k=='scope':continue
 q=Path(lit[k]);assert q.exists(),q;lit[k+'_sha256']=hashlib.sha256(q.read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(lit,ensure_ascii=False,indent=2)+'\n');print(p,p.stat().st_size,len(w['finite_data']))
