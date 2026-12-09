"""Exact non-AS boundary tops and complete AS criterion on the finite-projection curve."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_other_s_all_closed import regular_coordinates
from first_I_resonant_other_s_Pzero_boundary import verify_Pzero_boundary
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_finite_projection_boundary'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text());load=lambda p:json.loads((ROOT/p).read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for item in inp['parents']:assert load(item['certificate'])['status']==item['status']
 typed=regular_coordinates(ROOT,load(inp['uniform_literals']),load(inp['projective_literals']),load(inp['local_literals']));rank=verify_Pzero_boundary(typed);assert len(rank['both_z_branches'])==2
 report={'status':'PASS_OTHER_S_PZERO_MINUSDELTA_DEGENERATE_TOP_AND_COMPLETE_FINITE_PROJECTION_CURVE_AS_CRITERION','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_boundary_rank_verification':rank,'finite_projection_domain':'u in k*','AS_iff':'u not in {delta,-delta,delta^2}','Pzero_u_minusdelta_has_AS_candidates_from_other_families':True,'all_closed_original_candidate_exhaustion':False,'infinite_projection_boundaries_classified':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
