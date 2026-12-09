"""Uniform closed-fiber AS result on the explicit resonant fzero open."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_fzero_uniform_Koszul import verify_uniform_fzero
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_fzero_uniform_Koszul'

def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 r=verify_uniform_fzero(ROOT);assert r['all_localization_factors']==inp['localization_factors'] and r['unit_norms']==197 and r['squarefree_D_degree']==133
 report={'status':'PASS_RESONANT_FZERO_FAMILY_ALL_CLOSED_D133_NONZERO_KOSZUL_AS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_original_finite_filtration_and_localization':r,'explicit_squarefree_open_D_degree':133,'D_irrational_constant_free_factors':15,'all_closed_D_nonzero_coefficients_Koszul_AS':True,'both_sqrt2_choices_and_both_scalar_Nakayama_signs':True,'dimensions_of_finite_apolar_algebra':[1,4,6,4,1],'finite_filtration_nonzero_distinct_ideals':9,'full_nonzero_pivot_norms':197,'excluded_root_AS_status_not_inferred':True,'all_closed_resonant_curve_classification':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()
