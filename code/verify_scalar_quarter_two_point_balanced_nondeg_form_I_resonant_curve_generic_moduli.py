"""Generic resonant class-cover quotient by the complete normalizer."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_moduli_quotient import verify_moduli_quotient
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_curve_generic_moduli'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 parent=json.loads((ROOT/inp['isomorphism_parent_certificate']).read_text());assert parent['status']=='PASS_GENERIC_RESONANT_CURVE_SIX_FULL_GRADED_ISOMORPHISM_CLASSES_AND_AUTOMORPHISMS' and parent['full_graded_classes_per_fixed_generic_projection_and_Nakayama_sign']==6
 r=verify_moduli_quotient(ROOT);assert r['rational_components']==2 and r['elliptic_components']==1 and r['actual_original_reflection'][2]['hyperelliptic_Z_reflection_sign']==-1
 report={'status':'PASS_GENERIC_RESONANT_FULL_ISOMORPHISM_CLASS_COVER_TWO_RATIONAL_AND_ONE_ELLIPTIC_COMPONENTS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_exact_class_cover_verification':r,'generic_class_cover_function_fields':['k(u)','k(u)','k(Eprime):Y^2=X^3-10*X^2+17*X'],'elliptic_component_j_invariant':'941192/289','degrees_over_projection_quotient':[2,2,2],'generic_full_Aut_groups':['Gm x mu2','Gm','Gm'],'both_Nakayama_signs_separate':True,'all_closed_coefficients_classified':False,'uniform_AS_open_set_of_closed_coefficients_proved':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
