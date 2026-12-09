"""All three removed closed values: n7 generator transfer and a complementary r graph."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_third_degree37_open import verify_degree37_open
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree37_open'

def main():
    st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
    for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
    for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
    original=(ROOT/inp['original_degree40_proof']).read_text();rendered=(ROOT/inp['unique_label_degree40_proof']).read_text()
    assert rendered.replace('QBGIR40A','QBGIRX')==original
    with gzip.open(ROOT/inp['parent_literals'],'rt')as f:parent=json.load(f)
    with gzip.open(ROOT/inp['degree40_literals'],'rt')as f:d40=json.load(f)
    graph=json.loads((ROOT/inp['graph_literals']).read_text());assert graph['status']=='PASS_COMPLEMENT_198_R_GRAPH_FULL16_UNIT_COVER'
    ref=json.loads((ROOT/inp['filtration_reference']).read_text());result=verify_degree37_open(ROOT,parent,d40,graph,ref)
    out={'status':'PASS_RESONANT_THIRD_ELLIPTIC_DEGREE37_ALL_CLOSED_AS_OPEN',
         'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],
         'fresh_source_n7_transfer_and_complement_graph':result,
         'all_closed_D37_nonzero_Koszul_AS':True,'all_r_Nakayama_signs_and_geometric_branches':True,
         'D37_squarefree_degree':37,'D37_factor_count':11,
         'remaining37_roots_and_infinite_parameter_classified':False,
         'third_full_closed_isomorphism_and_original_candidate_exhaustion':False,'full_AS4_classification':False,
         'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
         'limitations':inp['limitations'],'seconds':time.monotonic()-st}
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(out['status'],out['seconds'],flush=True)

if __name__=='__main__':main()
