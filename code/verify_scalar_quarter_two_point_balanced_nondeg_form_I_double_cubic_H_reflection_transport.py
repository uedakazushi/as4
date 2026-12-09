"""Transport the proved original H theorem by the actual generator reflection."""
from pathlib import Path
import hashlib,json,shutil,subprocess,sys,tempfile,time
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_H_reflection_transport'
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
 started=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(ip))
 for path,h in inp['pinned_sha256'].items():assert sha(ROOT/path)==h,('PIN_MISMATCH',path)
 parent=json.load(open(ROOT/inp['H_certificate']));assert parent['status']=='PASS_ALL_CLOSED_ORIGINAL_H_CURVE_PUNIT_RANK6_CANDIDATES_NON_AS_WITHOUT_L_OR_FLAT_SIX_ASSUMPTIONS'
 assert parent['input_sha256']==sha(ROOT/inp['H_input'])and parent['pinned_files']==914
 assert parent['all_closed_H_on_declared_S_base_covered']and not parent['original_L_zero_assumed']and not parent['fixed_flat_six_containment_assumed']
 assert len(parent['all_ten_serial_source_bound_exact_unit_prefix_replays'])==10 and sum(r['unit_pivots']for r in parent['all_ten_serial_source_bound_exact_unit_prefix_replays'])==2200
 assert len(parent['all_ten_actual_source_all_word_integer_positive_frames'])==len(parent['all_ten_real_nonminor_plus_one_same_witness_negatives'])==10
 scratch=Path(tempfile.mkdtemp(prefix='as4-original-H-reflection-'));(scratch/'work').mkdir();print('FRESH_ORIGINAL_H_REFLECTION_SCRATCH',scratch,flush=True)
 for name in ['code','research_inputs']:(scratch/name).symlink_to(ROOT/name,target_is_directory=True)
 source=(ROOT/inp['transport_source']).read_text();positive=scratch/'work/6680_original_reflection_full_transport.py';positive.write_text(source)
 def run(path,log,expected):
  with log.open('w')as f:p=subprocess.run([sys.executable,path],cwd=scratch,stdout=f,stderr=subprocess.STDOUT)
  assert p.returncode==expected,(path,p.returncode,str(log))
 try:
  run(positive,scratch/'positive.txt',0);transport=json.load(open(scratch/'work/6680_original_reflection_full_transport.json'))
  assert transport['status']=='PASS_GLOBAL_ORIGINAL_J_INVOLUTION_GENERATOR_REFLECTION_C_CONGRUENCE_AND_SELECTED_P_PRESERVATION'
  for key in ['all144_J_swap_J_components_identity','all144_original_C_congruence_components_equal','all192_original_generator_frame_transport_components_equal','selected_first_six_Pfaffian_identity_verified_directly','rank6_and_selected_Punit_preserved_all_closed_coefficients','base_S_transforms_as_minus_S_over_kappa_fourth','reflected_H_equals_kappa_times_H_of_inverse','H_and_reflection_disjoint_on_S_base']:assert transport[key],key
  assert transport['full12_congruence_determinant']==transport['first_six_congruence_block_determinant']==1
  for path,h in transport['source_sha256'].items():assert inp['pinned_sha256'][path]==h
  marker="assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'";assert source.count(marker)==1
  negative=source.replace(marker,'transport[6][7]+=one\n'+marker);bad=scratch/'work/negative_nonselected_original_C_component.py';bad.write_text(negative)
  run(bad,scratch/'negative.txt',1);assert 'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'in(scratch/'negative.txt').read_text()
  report={'status':'PASS_ORIGINAL_ALL_CLOSED_H_AND_REFLECTED_H_CURVES_NON_AS_BY_GLOBAL_GENERATOR_REFLECTION','scope':inp['scope'],'proved_H_parent_certificate_sha256':sha(ROOT/inp['H_certificate']),'fresh_original_reflection_transport':transport,'actual_nonselected_original_C_component_plus_one_rejected':{'row':6,'column':7,'all_N_J_D_and_selected_P_source_inputs_unchanged':True,'checker_exit_code':1},'H_curve':'(k+5)*tau-6*k+6=0','reflected_curve':'(5*k+1)*tau+6*k-6=0','both_curves_disjoint_on_declared_S_base':True,'original_L_or_flat_six_assumed':False,'full_AS4_complete':False,'independent_audit':'pending','novelty':'unsearched','input_sha256':sha(ip),'pinned_files':len(inp['pinned_sha256']),'limitations':inp['limitations'],'seconds':time.monotonic()-started}
 except BaseException:print('FAILED_ORIGINAL_H_REFLECTION_SCRATCH_PRESERVED',scratch,flush=True);raise
 else:shutil.rmtree(scratch)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
