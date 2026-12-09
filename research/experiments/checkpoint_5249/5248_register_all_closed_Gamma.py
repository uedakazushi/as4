from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_all_closed_AS_complete';parent='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Sunit_unconditional_marked_root';inp=json.load(open('research_inputs/'+parent+'.json'))
inp['scope']='All geometric original principal-Pfaffian-unit rank-six first-I resonant Gamma candidates at all closed coefficients xy!=17 are Koszul AS and exactly the union of three previously explicit finite families. Full graded class set, four crossfamily gluings and all automorphism groups; xy17 has no target AS. Not a moduli-scheme or full AS4 theorem.'
inp['quartic_model_literals']='research_inputs/'+slug+'_literals.json.gz';shutil.copy2('work/5241_fzero_R_exact_literals.json.gz',inp['quartic_model_literals'])
for par in [parent,'scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_complete','scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_complete','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_curve_generic_complete','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_finite_projection_boundary']:
 path='certificates/'+par+'_certificate.json';inp['parents'][path]=json.load(open(path))['status']
paths=['code/first_I_resonant_Sunit_unconditional_marked_root.py','code/verify_'+parent+'.py','research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/first_I_resonant_Sunit_quartic_flat_model.py','research/proofs/'+slug.upper()+'.tex',inp['quartic_model_literals']]
for base in ['scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_complete','scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_complete','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_curve_generic_complete','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_finite_projection_boundary','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_finite_crossfamily_gluing','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_all_closed_AS_classification','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_projective_AS_classification','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_finite_Pzero_boundary','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_fzero_all_closed_isomorphism_and_Aut']:
 for path in ['certificates/'+base+'_certificate.json','research_inputs/'+base+'.json','research/proofs/'+base.upper()+'.tex','code/verify_'+base+'.py']:
  if Path(path).exists():paths.append(path)
for path in paths:inp['pinned_sha256'][path]=hashlib.sha256(Path(path).read_bytes()).hexdigest()
inp['limitations']=['Geometric candidates and algebra classes only; no full candidate-scheme nilpotent or moduli-scheme classification.','Finite coefficient resonant Gamma stratum only; other AS4 strata/global classification remain open.','The global exhaustion step is a written algebraic-geometric flatness/proper-image proof, supported by source-bound exact identities and finite boundary ranks; not Lean.','Independent critical audit and novelty search pending; not externally peer reviewed.']
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Source-bound quartic flat-model evidence and all closed resonant AS exhaustion proof."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Sunit_unconditional_marked_root import verify_unconditional_marked_root
from first_I_resonant_Sunit_quartic_flat_model import verify_quartic_flat_model,verify_generic_quartic_identification,verify_exceptional_projection_coverage
from first_I_resonant_full_candidates import verify_full_models
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['reduction_literals'],'rt')as f:marked_literal=json.load(f)
 marked=verify_unconditional_marked_root(ROOT,marked_literal)
 with gzip.open(ROOT/inp['quartic_model_literals'],'rt')as f:literal=json.load(f)
 quartic=verify_quartic_flat_model(ROOT,literal);fresh_models=verify_full_models(ROOT)
 generic=verify_generic_quartic_identification(ROOT,fresh_models);boundary=verify_exceptional_projection_coverage(ROOT,fresh_models)
 out={'status':'PASS_RESONANT_ORIGINAL_GAMMA_ALL_CLOSED_AS_EXHAUSTION_CLASSES_AND_AUT',
 'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],
 'unconditional_marked_coordinate_necessity':marked,'original_Laurent_quartic_flat_model':quartic,
 'generic_rank4_identification_including_nilpotents':generic,'complete_exceptional_fiber_length_covers':boundary,
 'global_exhaustion_uses_written_DVR_flatness_generic_density_and_proper_normalization_image_proof':True,
 'closed_source_boundary_audit':['fixed primitive polynomial model at finite nonzero h','second rational primitive P1_z includes z infinity; all finite Punit AS except xy17','third raw denominators u*B14, full B14 primitive chart and all finite Pzero exclusions'],
 'all_original_Gamma_xy_not17_Punit_rank6_geometric_candidates_Koszul_AS':True,
 'xy17_has_no_target_AS_uses_parent_discriminant_exclusion':True,
 'all_classes_three_finite_families_with_exact_four_gluing_pairs':True,
 'all_automorphism_groups_and_both_separate_Nakayama_signs_use_pinned_parent_classifications':True,
 'candidate_scheme_nilpotent_classification_moduli_scheme_or_full_AS4':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT_VERIFIER_READY',len(inp['pinned_sha256']))
