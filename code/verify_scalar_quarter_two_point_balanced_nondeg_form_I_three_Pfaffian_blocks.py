"""Generic first-I Q15 as three Pfaffian blocks, CM of dimension3 and degree125."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_cubic_syzygy_structure import verify as verify_parent
from first_I_three_Pfaffian_blocks import verify
from generic_skew_five_cycle import verify_five_cycle,verify_generic_Pfaffian
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_three_Pfaffian_blocks'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 def check(pins):
  for path,expected in pins.items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 check(inp['pinned_sha256']);parent=json.loads((ROOT/inp['parent_input']).read_text());check(parent['pinned_sha256']);pl=json.loads((ROOT/parent['literal']).read_text());pr=verify_parent(ROOT,pl);lit=json.loads((ROOT/inp['literal']).read_text());art=json.loads(gzip.decompress((ROOT/inp['artinian_literal']).read_bytes()));result=verify(ROOT,lit,art,pl);cycle=verify_five_cycle();generic=verify_generic_Pfaffian();report={'status':'PASS_GENERIC_FIRST_I_Q15_THREE_PFAFFIAN_BLOCKS_COHEN_MACAULAY_DIMENSION3_DEGREE125','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'parent_universal_cubic_replay':pr,'original_block_and_generic_height_replay':result,'five_cycle_free_module':cycle,'generic_skew_Pfaffian_initial_ring':generic,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','full_AS4_classification':False,'limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
