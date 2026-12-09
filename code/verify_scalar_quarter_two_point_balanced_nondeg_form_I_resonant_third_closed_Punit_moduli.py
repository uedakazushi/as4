"""Source-bound closed third P-unit isomorphism/Aut and elliptic punctures audit."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_third_closed_Punit_moduli import verify_closed_Punit_moduli
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_closed_Punit_moduli'
def main():
    st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
    for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
    for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
    with gzip.open(ROOT/inp['degree40_literals'],'rt')as f:d40=json.load(f)
    r=verify_closed_Punit_moduli(ROOT,d40)
    out={'status':'PASS_RESONANT_THIRD_ALL_CLOSED_PUNIT_ELLIPTIC_CLASSES_AND_AUT',
        'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_source_coordinate_and_quotient_audit':r,
        'all_closed_finite_nonzero_third_Punit_graded_classes_and_full_Aut':True,
        'elliptic_quotient':'Z^2=X^3-10X^2+17X','removed_points':['O','(9,6r)','(9,-6r)','(1,-2r)','(17,-34r)'],
        'ordinary_Aut':'Gm','exceptional_Aut_point':'(25,-70r)','exceptional_Aut':'Gm x mu2',
        'both_Nakayama_signs_separate':True,'cross_component_identifications_Pzero_AS_u0_infinity_and_exhaustion':False,
        'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
        'limitations':inp['limitations'],'seconds':time.monotonic()-st}
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
