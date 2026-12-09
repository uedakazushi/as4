from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Sunit_unconditional_marked_root';parent='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Sunit_marked_root_necessity';inp=json.load(open('research_inputs/'+parent+'.json'));inp['scope']='All closed resonant Gamma original P-unit Sunit candidates have A=2H(y-2H-C), H^3-yH²+xH-1=0. Outside xy1/17 all coordinates follow the Laurent-H-only model; w=v11 may vanish. Exact three-original-quadric identity removes previous explicit hypothesis; remaining Pfaffian exhaustion not claimed.'
inp['parents']['certificates/'+parent+'_certificate.json']='PASS_RESONANT_SUNIT_UNCONDITIONAL_DHC_AND_EXPLICITLY_CONDITIONAL_MARKED_ROOT_LAURENT_REDUCTION'
for q in ['code/first_I_resonant_Sunit_marked_root_necessity.py','code/verify_'+parent+'.py','research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/first_I_resonant_Sunit_unconditional_marked_root.py','research/proofs/'+slug.upper()+'.tex']:inp['pinned_sha256'][q]=hashlib.sha256(Path(q).read_bytes()).hexdigest()
inp['limitations']=['Marked-coordinate necessity only; remaining original Pfaffian solution set and AS sufficiency not exhausted.','Laurent odd-coordinate presentation requires xy!=1,17; xy1 is classified by a separate parent.','No full AS4 classification; independent audit/novelty search pending; not Lean.']
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Unconditional marked-root necessity from the exact correct three-Q residual."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Sunit_unconditional_marked_root import verify_unconditional_marked_root
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['reduction_literals'],'rt')as f:literal=json.load(f)
 result=verify_unconditional_marked_root(ROOT,literal)
 out={'status':'PASS_RESONANT_SUNIT_ALL_CLOSED_UNCONDITIONAL_MARKED_ROOT_AND_LAURENT_COORDINATE_NECESSITY',
 'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_reconstruction_and_all_exact_identities':result,
 'global_A_and_cubic_necessary':True,'all_closed_xy_not1_or17_Laurent_coordinate_necessity':True,
 'w_v11_may_vanish':True,'both_Nakayama_signs':True,'all_residual_Pfaffian_exhaustion_AS_sufficiency_and_full_AS4':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
''');print('READY',len(inp['pinned_sha256']))
