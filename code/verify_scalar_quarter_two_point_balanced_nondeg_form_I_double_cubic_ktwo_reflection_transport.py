"""Transport the frozen all-closed kappa=2 theorem by actual generators."""
from pathlib import Path
import hashlib,json,shutil,subprocess,sys,tempfile,time
from flint import fmpq_mpoly_ctx,fmpq
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_reflection_transport'
def sha(path):
 with Path(path).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
 started=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(ip))
 for path,h in inp['pinned_sha256'].items():assert sha(ROOT/path)==h,('PIN_MISMATCH',path)
 parent=json.load(open(ROOT/inp['parent_certificate']));assert parent['status']=='PASS_ENTIRE_FIXED_KAPPA2_DOUBLE_ROOT_COEFFICIENT_CURVE_ALL_CLOSED_T_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS'
 assert parent['input_sha256']==sha(ROOT/inp['parent_input'])and parent['pinned_files']==814
 assert parent['all_r_T_root_choices_and_both_Nakayama_signs']and parent['original_L3_and_additional_A3_necessity_by_pinned781_782']
 assert len(parent['all_six_positive_integer_all_word_reports'])==len(parent['all_six_actual_nonminor_target_word_negatives'])==6
 assert parent['Tzero_global_classification_parent_and_discriminant']['Delta']=='0'
 scratch=Path(tempfile.mkdtemp(prefix='as4-khalf-reflection-'));(scratch/'work').mkdir()
 for name in ['code','research_inputs']:(scratch/name).symlink_to(ROOT/name,target_is_directory=True)
 source=(ROOT/inp['transport_source']).read_text();positive=scratch/'work/positive.py';positive.write_text(source)
 def run(path,log,expected):
  with log.open('w')as f:p=subprocess.run([sys.executable,path],cwd=scratch,stdout=f,stderr=subprocess.STDOUT)
  assert p.returncode==expected,(str(log),p.returncode)
 try:
  run(positive,scratch/'positive.txt',0);transport=json.load(open(scratch/'work/6680_original_reflection_full_transport.json'))
  assert transport['status']=='PASS_GLOBAL_ORIGINAL_J_INVOLUTION_GENERATOR_REFLECTION_C_CONGRUENCE_AND_SELECTED_P_PRESERVATION'
  for field in ['all144_J_swap_J_components_identity','all144_original_C_congruence_components_equal','all192_original_generator_frame_transport_components_equal','selected_first_six_Pfaffian_identity_verified_directly','rank6_and_selected_Punit_preserved_all_closed_coefficients']:assert transport[field],field
  assert transport['full12_congruence_determinant']==transport['first_six_congruence_block_determinant']==1
  for path,h in transport['source_sha256'].items():assert inp['pinned_sha256'][path]==h
  marker="assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'";assert source.count(marker)==1
  negative=scratch/'work/negative.py';negative.write_text(source.replace(marker,'transport[6][7]+=one\n'+marker));run(negative,scratch/'negative.txt',1)
  assert 'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'in(scratch/'negative.txt').read_text()
  ctx=fmpq_mpoly_ctx.get(('k','tau'));k,tau=ctx.gens();curve=k-2;transformed=ctx.from_dict({(1-e[0],e[1]):c for e,c in curve.to_dict().items()});assert transformed==1-2*k
  assert ctx.from_dict({(1-e[0],e[1]):c for e,c in (2*k-1).to_dict().items()})==2-k
  half=fmpq(1,2);assert 1/half==2 and half!=0
  r={'status':'PASS_ALL_CLOSED_KAPPA_HALF_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS_BY_GLOBAL_GENERATOR_REFLECTION','scope':inp['scope'],'frozen_kappa_two_parent_certificate_sha256':sha(ROOT/inp['parent_certificate']),'fresh_global_original_generator_transport':transport,'actual_nonselected_C_6_7_plus_one_rejected':True,'all144_J_swap_J_components_identity':True,'all144_original_C_congruence_components_equal':True,'all192_actual_generator_frame_components_equal':True,'selected_first_six_Pfaffian_preserved_exactly':True,'kappa_times_inverse_curve':str(transformed),'original_curve':'k-2=0','reflected_curve':'2*k-1=0','parameter_action':'r->1/r,kappa->1/kappa,tau=T^2 fixed','all_r_roots_and_all_closed_T_including_zero':True,'both_Nakayama_signs':True,'original_L_or_fixed_flat_six_assumed':False,'parent_verifier_rerun_or_certificate_overwritten':False,'additional_AS_localization_units':['k-2','2*k-1'],'other_Pzero_charts_classified':False,'full_AS4_complete':False,'independent_audit':'pending','novelty':'unsearched','input_sha256':sha(ip),'pinned_files':len(inp['pinned_sha256']),'limitations':inp['limitations'],'seconds':time.monotonic()-started}
 except BaseException:print('FAILED_SCRATCH_PRESERVED',scratch,flush=True);raise
 else:shutil.rmtree(scratch)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n');print(r['status'],r['pinned_files'],r['seconds'],flush=True)
if __name__=='__main__':main()
