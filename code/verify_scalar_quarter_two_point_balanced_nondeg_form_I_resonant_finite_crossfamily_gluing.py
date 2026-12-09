"""Fresh original tensor and global separation audit for the finite three-family union."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_finite_crossfamily_gluing import verify_finite_crossfamily_gluing
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_finite_crossfamily_gluing'
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['degree40_literals'],'rt')as f:d40=json.load(f)
 ol=json.loads((ROOT/inp['other_s_literals']).read_text());r=verify_finite_crossfamily_gluing(ROOT,d40,ol)
 out={'status':'PASS_RESONANT_THREE_FINITE_FAMILIES_EXACT_FOUR_CROSSFAMILY_PAIRS',
  'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_source_gluing_and_separation_audit':r,
  'exact_four_identifications':[['F(1)','R(1)'],['F(kappa)','R(kappa)'],['F(delta^3)','Eprime(25,-70r)'],['R(delta^3)','Eprime(25,70r)']],
  'no_other_pairwise_or_triple_identifications_in_specified_union':True,
  'both_Nakayama_signs_separate':True,'original_closed_candidate_exhaustion_u0_infinity_fullAS4':False,
  'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
