"""Complete closed-parameter AS existence on the resonant coefficient quartic."""
from pathlib import Path
import sys,json,hashlib,time
import sympy as S
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_fzero_projective_Koszul import verify_primitive_fzero
from first_I_resonant_fzero_projective_local_covers import verify_local_covers
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_curve_all_closed_AS_existence'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 negative=json.loads((ROOT/inp['discriminant_exclusion_certificate']).read_text());assert negative['status']=='PASS_ALLCLOSED_CUBIC_DISCRIMINANT_NO_TARGET_AS_REGULAR_ALGEBRAS'
 geometry=json.loads((ROOT/inp['normalization_geometry_certificate']).read_text());assert geometry['status']=='PASS_RESONANT_COEFFICIENT_QUARTIC_GEOMETRY_AND_TWO_GENERIC_KOSZUL_AS_CANDIDATES';assert geometry['fresh_original_candidate_geometry_and_specialization']['geometry']['basepoint_free_degree4_P1_map_and_inverse_verified']
 generic=verify_primitive_fzero(ROOT);assert generic['squarefree_D_degree']==103 and generic['factor_count']==12 and generic['primitive_V_polynomial_in_h'];literals=json.loads((ROOT/inp['local_cover_literals']).read_text());local=verify_local_covers(ROOT,literals,generic);assert local['ordinary_basis_exception_covers']==9 and local['remaining_Punit_component_covers']==2
 x,y=S.symbols('x y');G=8*x**3-x*x*y*y-70*x*y+8*y**3+343;D=x*x*y*y-4*x**3-4*y**3+18*x*y-27;assert S.expand(G+2*D-(x*y-17)**2)==0;assert 71**2-2*8**2==17**3
 report={'status':'PASS_ALLCLOSED_RESONANT_CURVE_AS_EXISTS_IFF_XY_NOT17','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_primitive_projective_fzero_generic_filtration':generic,'fresh_all_complete_Punit_local_covers':local,'resonant_curve':'8*x^3-x^2*y^2-70*x*y+8*y^3+343=0','exact_identity':'G+2*Disc(H^3-y*H^2+x*H-1)=(x*y-17)^2','all_closed_coefficients_AS_existence_iff':'x*y != 17','excluded_affine_projections':6,'excluded_coordinates':'x*y=17 and (x^3,y^3)=(71+8*sqrt2,71-8*sqrt2) or swapped','explicit_primitive_fzero_family_all_Punit_closed_points_Koszul_AS':True,'both_sqrt2_choices_and_both_scalar_Nakayama_signs':True,'all_closed_candidate_exhaustion_or_isomorphism_classification_proved':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
