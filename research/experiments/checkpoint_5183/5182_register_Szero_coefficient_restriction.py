from pathlib import Path
import json,hashlib,gzip,datetime,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_coefficient_restriction';parent='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_two_coordinate_atlas'
ip=Path('research_inputs/'+slug+'.json');inp=json.load(open('research_inputs/'+parent+'.json'))
inp['scope']='All closed first-I resonant Gamma original P-unit rank-six candidates on v4=0 satisfy (xy-17)(xy-33)=0; AS candidates lie at six distinct xy33 coefficient points, both Nak signs. Exact homogeneous QQ identity, not finite-field inference.'
inp.pop('unit_literals');inp['identity_literals']='research_inputs/'+slug+'_literals.json.gz'
inp['parents']['certificates/'+parent+'_certificate.json']='PASS_RESONANT_ALL_CLOSED_ORIGINAL_PUNIT_TWO_COORDINATE_ATLAS'
for p in ['code/first_I_resonant_Szero_V11zero_exclusion.py','code/verify_'+parent+'.py','research_inputs/'+parent+'.json','research_inputs/'+parent+'_unit_literals.json.gz','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/first_I_resonant_Szero_coefficient_restriction.py','research/proofs/'+slug.upper()+'.tex',inp['identity_literals']]:inp['pinned_sha256'][p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
inp['limitations']=['Necessary coefficient restriction only; no exhaustion of the six coefficient fibers yet.','No AS sufficiency or global classification follows from the identity.','Independent critical audit and novelty search pending; not a Lean formalization.']
ip.write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
s=Path('code/verify_'+parent+'.py').read_text().replace('from first_I_resonant_Szero_V11zero_exclusion import verify_two_coordinate_atlas','from first_I_resonant_Szero_coefficient_restriction import verify_Szero_coefficient_restriction').replace(parent,slug).replace("inp['unit_literals']","inp['identity_literals']").replace('verify_two_coordinate_atlas(ROOT,literal)','verify_Szero_coefficient_restriction(ROOT,literal)').replace('PASS_RESONANT_ALL_CLOSED_ORIGINAL_PUNIT_TWO_COORDINATE_ATLAS','PASS_RESONANT_ORIGINAL_SZERO_PUNIT_XY17_OR33_AND_AS_ONLY_SIX_XY33_POINTS').replace("'fresh_original_source_and_QQ_unit_identity'","'fresh_original_source_and_QQ_quintic_identity'").replace("'all_closed_resonant_original_Punit_candidates_in_Dv4_union_Dv11':True","'all_closed_Szero_Punit_candidates_satisfy_xy17_or33':True,\n  'Szero_AS_candidates_only_six_distinct_xy33_coefficient_pairs':True")
Path('code/verify_'+slug+'.py').write_text(s)
print('INPUT_VERIFIER_READY',len(inp['pinned_sha256']))
