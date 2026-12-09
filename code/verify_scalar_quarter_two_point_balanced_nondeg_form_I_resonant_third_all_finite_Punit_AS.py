"""All finite nonzero P-unit branches: exact separation and376 fixed core-rank witnesses."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_third_all_finite_Punit_AS import verify_all_finite_Punit
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_all_finite_Punit_AS'

def main():
    st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
    for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
    for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
    with gzip.open(ROOT/inp['parent_literals'],'rt')as f:parent=json.load(f)
    with gzip.open(ROOT/inp['degree40_literals'],'rt')as f:d40=json.load(f)
    with gzip.open(ROOT/inp['rank_literals'],'rt')as f:units=json.load(f)
    assert units['status']=='PASS_ALL8_PUNIT_BOUNDARY_GRAPHS_EACH47_CORE_POSITIVE_RANKS'
    result=verify_all_finite_Punit(ROOT,parent,d40,units)
    out={'status':'PASS_RESONANT_THIRD_ALL_FINITE_NONZERO_PUNIT_KOSZUL_AS',
        'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],
        'fresh_source_exact_Punit_graphs_and47_core_filtration':result,
        'all_closed_nonzero_u_Punit_members_Koszul_AS':True,
        'all_r_Nakayama_signs_and_geometric_branches':True,
        'Pzero_member_AS_classification_and_u0_infinity':False,
        'third_full_closed_isomorphism_and_original_candidate_exhaustion':False,'full_AS4_classification':False,
        'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
        'limitations':inp['limitations'],'seconds':time.monotonic()-st}
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(out['status'],out['seconds'],flush=True)

if __name__=='__main__':main()
