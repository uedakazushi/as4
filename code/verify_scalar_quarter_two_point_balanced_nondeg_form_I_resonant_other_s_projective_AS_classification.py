"""Primitive other-s curve, boundary AS transfers, E77 open and full AS orbit data."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_other_s_projective_classification import verify_projective_classification
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_projective_AS_classification'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for item in inp['parents']:
  cert=json.loads((ROOT/item['certificate']).read_text());assert cert['status']==item['status']
 literals=json.loads((ROOT/inp['projective_literals']).read_text());points=json.loads((ROOT/inp['finite_filtration_literals']).read_text());r=verify_projective_classification(ROOT,literals,points);assert r['two_chart_AS_open_QQ_E_degree']==77 and len(r['closed_boundary_AS_and_full_Aut_transfers'])==2 and r['whole256_actual_J_and_g_actions_verified']
 report={'status':'PASS_OTHER_S_PRIMITIVE_CLOSED_BOUNDARY_AS_E77_OPEN_AND_COMPLETE_AS_ORBIT_CLASSIFICATION','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_geometry_actions_and_two_chart_cover':r,'all_closed_E77_nonzero_AS':True,'two_extra_closed_boundary_AS_points':[0,'infinity'],'conditional_on_AS_full_fixed_r_isomorphism_iff':'u(zprime)=u(z)','conditional_on_AS_full_Aut':{'z0_and_infinity':'Gm x mu2','other_AS_points':'Gm'},'exact_common_AS_classes_with_explicit_fixed_family':['u=kappa','u=1'],'all_remaining_E77_roots_AS_status_classified':False,'all_closed_original_candidate_exhaustion':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
