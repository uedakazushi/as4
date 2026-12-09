"""Fixed kappa=3 original closed chart: proof uses fresh sources and integer rows.
No interpolation, finite-field rank, discovery frame, or operator trace is trusted.
"""
from pathlib import Path
from fractions import Fraction
import gzip,json,hashlib,struct,subprocess,sys,time,shutil
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
from first_I_double_cubic_generic_necessity import flint_flags

def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verify_kminus5_closed(root,inp,scratch):
 root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=False);work=scratch/'work';work.mkdir();started=time.monotonic()
 for name in ['code','research_inputs']:(scratch/name).symlink_to(root/name,target_is_directory=True)
 for item in inp['archive_sources']:
  data=(root/item['archive']).read_bytes();data=gzip.decompress(data)if item['gzip']else data;assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
 stages=[]
 def run(cmd,name,expected=0):
  t=time.monotonic()
  with(work/(name+'.txt')).open('w')as f:r=subprocess.run(list(map(str,cmd)),cwd=scratch,stdout=f,stderr=subprocess.STDOUT)
  assert r.returncode==expected,('KMINUS5_STAGE_FAILED',name,r.returncode,str(scratch));stages.append({'stage':name,'seconds':time.monotonic()-t});print('KMINUS5_STAGE',name,stages[-1]['seconds'],flush=True)
 for name in ['6673_original_first_I_global_kernel_binding.py','6300_two_parameter_double_root_original_source.py','6307_export_two_parameter_all_source_raw.py']:run([sys.executable,work/name],name)
 kernel=json.load(open(work/'6673_original_first_I_global_kernel_binding.json'));assert kernel['uniform_constraint_rank']==54 and kernel['kernel_dimension']==12 and not kernel['inverted_coefficient_parameters'];assert sha(work/'6307_two_parameter_original_all_source.bin')==inp['original_1665_plus12_raw_sha256']
 prefixexe=work/'prefix';run(['g++','-O2','-std=c++17',work/'6308_two_parameter_unit_prefix.cpp',*flint_flags(root),'-o',prefixexe],'compile_QQ_k_tau_only_prefix')
 acc={3000+j:{'QQscalar':Fraction(1),'k_power':0,'tau_power':0}for j in range(12)};prefix_reports=[]
 for stage in inp['original_prefix_stages']:
  prefix=stage['prefix'];source=work/stage['input_name'];run([prefixexe,source,work/prefix,'900',work/stage['pivots_name']],prefix)
  report=json.load(open(work/(prefix+'_report.json')));assert report['stop']=='PRESCRIBED_PREFIX_COMPLETE'and report['unit_pivots']==stage['unit_pivots'];assert report['target_unit_scales']==stage['target_unit_scales'];assert sha(work/(prefix+'_residual.bin'))==stage['residual_sha256'];source.unlink()
  for u in report['target_unit_scales']:
   a=acc[u['key']];a['QQscalar']*=Fraction(u['QQscalar']);a['k_power']+=u['k_power'];a['tau_power']+=u['tau_power']
  prefix_reports.append(report)
 composed=[dict(key=k,QQscalar=str(a['QQscalar']),k_power=a['k_power'],tau_power=a['tau_power'])for k,a in sorted(acc.items())];assert composed==inp['composed_twelve_target_units'];(work/'6319_composed_three_stage_unit_prefix.json').write_text(json.dumps({'composed_target_unit_scales':composed,'total_unit_pivots':817}))
 text=(work/'6319_construct_three_L_residual_targets.py').read_text();cut="\nZ=json.load(open('work/6251_";assert text.count(cut)==1;text=text.split(cut)[0]+'\nPath("work/fresh_L_phase_report.json").write_text(json.dumps({"reports":reports},indent=2)+"\\n")\n';(work/'fresh_PL.py').write_text(text);run([sys.executable,work/'fresh_PL.py'],'original_L_phases_and_PL_combinations')
 Lroot=work/'6319_three_L_residual_source.bin';assert sha(Lroot)==inp['original_L_root_sha256'];(work/'6316_two_parameter_unit_prefix_stage3_residual.bin').unlink()
 phase=json.load(open(work/'fresh_L_phase_report.json'))
 for r,expected in zip(phase['reports'],inp['original_L_descent_and_multiplier']):
  assert all(r[k]==v for k,v in expected.items())
 exe=work/'integer';run(['g++','-O2','-std=c++17',root/'code/first_I_double_cubic_signed_constant_integer_rows.cpp',*flint_flags(root),'-lz','-lcrypto','-o',exe],'compile_standalone_integer_verifier')
 def integer(label,matrix,Wpath,Wsha,endpoint,counts):
  prefix=work/(label+'_integer');run([exe,matrix,root/Wpath,prefix,Wsha,str(endpoint),'-5'],label+'_all_original_integer_rows')
  r=json.load(open(str(prefix)+'_report.json'));assert r['status']=='PASS_FRESH_ORIGINAL_SIGNED_KAPPA_INTEGER_SOURCE_WITNESS_IDENTITIES';assert(r['rows'],r['sources'],r['targets'])==counts
  assert r['integer_polynomial_identities']==counts[0]*3 and r['actual_target_numerator_plusone_rejections']==3
  assert r['all_original_input_bytes_hashed_EOF_verified'] and r['original_root_raw_sha256']==sha(matrix) and r['source_witness_raw_sha256']==Wsha
  return r
 Lproof=integer('L',Lroot,inp['L_witness'],inp['L_witness_raw_sha256'],2,(516,848,3));Lroot.unlink()
 sourcejson=json.load(open(work/'6300_two_parameter_double_root_original_source.json'));assert hashlib.sha256(json.dumps({k:v for k,v in sourcejson.items()if k!='seconds'},sort_keys=True,separators=(',',':')).encode()).hexdigest()==inp['original_source_canonical_sha256']
 Bmatrix=work/'original_B.bin';run([sys.executable,root/'code/first_I_double_cubic_signed_original_B.py',work/'6300_two_parameter_double_root_original_source.json',work/'fresh_L_phase_report.json',root/inp['input_path'],Bmatrix,work/'fresh_B','-5'],'fresh_original_B_Q15_and_all495Pf_no_B_assumed')
 assert sha(Bmatrix)==inp['B_root_raw_sha256'];Bsource=json.load(open(work/'fresh_B_binding.json'))
 assert Bsource['G9_full_L_kernel_pivot_determinant']=='-4000' and Bsource['G6_full_B_kernel_pivot_diagonal']==[-60,-60,-120] and Bsource['same_G6_as_frozen_closed_flat_six_parent']
 Bproof=integer('B',Bmatrix,inp['B_witness'],inp['B_witness_raw_sha256'],4,(495,1170,3));Bmatrix.unlink()
 pc=fmpq_mpoly_ctx.get(('k',));k=pc.gen(0)
 disc=(k+2)**2*(2*k+1)**2-4*k*(k+2)**3-4*(2*k+1)**3+18*k*(k+2)*(2*k+1)-27*k*k;assert not disc
 assert (-5)*((-5)**2-1)!=0 # flat-six parent base after removing tau=0,4
 source=(root/inp['transport_source']).read_text();(work/'transport.py').write_text(source);run([sys.executable,work/'transport.py'],'fresh_universal_actual_generator_reflection')
 transport=json.load(open(work/'6680_original_reflection_full_transport.json'))
 for field in ['all192_original_generator_frame_transport_components_equal','all144_original_C_congruence_components_equal','all144_J_swap_J_components_identity','selected_first_six_Pfaffian_identity_verified_directly','rank6_and_selected_Punit_preserved_all_closed_coefficients']:assert transport[field]
 marker="assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'";assert source.count(marker)==1;(work/'bad_transport.py').write_text(source.replace(marker,'transport[6][7]+=one\n'+marker));run([sys.executable,work/'bad_transport.py'],'actual_nonselected_C_6_7_plusone_negative',1)
 assert 'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'in(work/'actual_nonselected_C_6_7_plusone_negative.txt').read_text()
 return {'status':'PASS_ALL_CLOSED_ORIGINAL_KAPPA_MINUS5_AND_RECIPROCAL_MINUS_FIFTH_PUNIT_RANK6_CANDIDATES_NON_AS','fresh_uniform_original_N':kernel,'fresh_original_prefix_reports':prefix_reports,'total_QQ_k_tau_unit_pivots':817,'fresh_original_L_descent_and_multiplier':inp['original_L_descent_and_multiplier'],'fresh_original_L_integer_proof':Lproof,'fresh_original_B_source':Bsource,'fresh_original_B_integer_proof':Bproof,'original_L_B_or_flat_six_containment_assumed':False,'same_G6_as_frozen_closed_flat_six_parent':True,'L_necessary_domain':'tau*(tau-2) != 0','B_necessary_domain':'tau*(tau-4) != 0 after necessary L','all_closed_coefficient_cover':['tau=0: original Tzero existence iff Delta!=0 and double-root Delta=0','tau=2: frozen original selected chart AS exclusion','tau=4: frozen original selected chart AS exclusion','tau*(tau-2)*(tau-4)!=0: L then B then full G6 then frozen closed-flat-six AS exclusion'],'Tzero_original_discriminant_identically_zero':True,'fresh_global_generator_reflection':transport,'actual_nonselected_C_6_7_plusone_rejected':True,'all_r_T_roots_and_both_Nakayama_signs':True,'additional_AS_localization_units':['k+5','5*k+1'],'other_Pzero_charts_or_full_AS4_classified':False,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}
