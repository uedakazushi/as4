"""Fresh source finite third P-zero exclusions and complete finite AS criterion."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_third_finite_Pzero_boundary import verify_finite_Pzero_boundary
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_finite_Pzero_boundary'
def main():
    st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
    for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
    for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
    r=verify_finite_Pzero_boundary(ROOT)
    out={'status':'PASS_RESONANT_THIRD_FINITE_PZERO_EXCLUSIONS_AND_ALL_FINITE_AS_IFF_PUNIT',
        'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_exact_boundary_audit':r,
        'all_finite_nonzero_primitive_third_top_candidates_AS_iff_Punit':True,
        'finite_class_set_and_full_Aut':'Inherited complete punctured-elliptic classification from728',
        'u0_infinity_cross_component_gluing_original_exhaustion_full_AS4':False,
        'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
        'limitations':inp['limitations'],'seconds':time.monotonic()-st}
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
