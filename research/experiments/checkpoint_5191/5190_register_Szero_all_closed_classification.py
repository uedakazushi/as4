from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_all_closed_classification';parent='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_coefficient_restriction'
inp=json.load(open('research_inputs/'+parent+'.json'));inp['scope']='All original first-I resonant Gamma P-unit rank-six AS candidates with v4=0, all closed coefficients/both Nak signs: exactly twelve normalized candidates at six xy33 pairs, all Koszul AS, exactly one graded class Eprime(17,+34r) per Nak, Aut Gm.';inp.pop('identity_literals');inp['fiber_literals']='research_inputs/'+slug+'_literals.json.gz'
inp['parents']['certificates/'+parent+'_certificate.json']='PASS_RESONANT_ORIGINAL_SZERO_PUNIT_XY17_OR33_AND_AS_ONLY_SIX_XY33_POINTS'
for p in ['code/first_I_resonant_Szero_coefficient_restriction.py','code/verify_'+parent+'.py','research_inputs/'+parent+'.json','research_inputs/'+parent+'_literals.json.gz','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/first_I_resonant_Szero_all_closed_classification.py','research/proofs/'+slug.upper()+'.tex',inp['fiber_literals'],'code/exact_gaussian_number_field.py','code/first_I_resonant_third_all_finite_Punit_AS.py','code/first_I_resonant_third_closed_Punit_moduli.py']:
 inp['pinned_sha256'][p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
inp['limitations']=['Original v4=0 P-unit AS chart only; v4 nonzero original candidate exhaustion remains open.','No moduli scheme/stack claim and no full AS4 classification.','Independent critical audit and novelty search pending; not a Lean formalization.']
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""All closed original Szero AS candidates via exact finite fibers and fresh third model."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Szero_all_closed_classification import verify_exact_finite_fiber,verify_third_model_coverage
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['fiber_literals'],'rt')as f:literal=json.load(f)
 finite=verify_exact_finite_fiber(ROOT,literal);coverage=verify_third_model_coverage(ROOT)
 out={'status':'PASS_RESONANT_ORIGINAL_SZERO_ALL_CLOSED_AS_CLASSIFICATION_UNIQUE_CLASS_PER_NAK_AUT_GM',
  'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],
  'exact_original_finite_fiber':finite,'fresh_third_source_coverage':coverage,
  'all_closed_Szero_Punit_AS_only_xy33_six_pairs':True,'exactly_two_distinct_normalized_candidates_per_coefficient':True,
  'all_twelve_candidates_Koszul_AS_via_parent_all_finite_Punit':True,
  'unique_graded_class_per_Nakayama_Eprime_X17_Zplus34r':True,'automorphism_group_Gm':True,'both_Nakayama_signs_separate':True,
  'original_Sunit_exhaustion_or_full_AS4':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
  'limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
''')
print('REGISTERED_INPUT_AND_VERIFIER',len(inp['pinned_sha256']))
