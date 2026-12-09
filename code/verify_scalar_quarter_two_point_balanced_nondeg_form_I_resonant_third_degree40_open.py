"""Fresh exact norm support and all-root positive rank covers for the third AS open."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_third_degree40_open import verify_degree40_open
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open'

def main():
    st=time.monotonic()
    ip=ROOT/'research_inputs'/(SLUG+'.json')
    inp=json.loads(ip.read_text())
    for path,expected in inp['pinned_sha256'].items():
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
    parent=json.loads((ROOT/inp['parent_certificate']).read_text())
    assert parent['status']=='PASS_RESONANT_THIRD_ELLIPTIC_ALL_CLOSED_AS_ON_EXPLICIT_NORM_PRODUCT_OPEN'
    with gzip.open(ROOT/inp['literal_coefficients'],'rt')as f:literals=json.load(f)
    with gzip.open(ROOT/inp['parent_literals'],'rt')as f:parent_literals=json.load(f)
    reference=json.loads((ROOT/inp['filtration_reference']).read_text())
    result=verify_degree40_open(ROOT,literals,parent_literals,reference)
    report={
        'status':'PASS_RESONANT_THIRD_ELLIPTIC_EXPLICIT_DEGREE40_ALL_CLOSED_AS_OPEN',
        'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
        'scope':inp['scope'],'fresh_source_exact_norms_and_all_root_rank_covers':result,
        'all_closed_D40_nonzero_Koszul_AS':True,'all_r_Nakayama_signs_and_geometric_branches':True,
        'D40_squarefree_degree':40,'D40_factor_count':13,
        'D40_roots_and_infinite_parameter_classified':False,
        'third_closed_isomorphism_and_original_candidate_exhaustion':False,
        'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending',
        'novelty_status':'unsearched','limitations':inp['limitations'],
        'seconds':time.monotonic()-st,
    }
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
