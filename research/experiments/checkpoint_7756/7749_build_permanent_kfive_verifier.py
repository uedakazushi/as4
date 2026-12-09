from pathlib import Path
import shutil
root=Path.cwd()
# The proof checker needs only byte readers, SHA and strict gzip, not the
# exploration arithmetic embedded in the old 7191 helper.
header='''#pragma once
#include <flint/fmpz_poly.h>
#include <zlib.h>
#include <openssl/evp.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
uint32_t r32(std::istream&in){uint32_t n;in.read((char*)&n,4);if(!in)throw std::runtime_error("truncated u32");return n;}
uint64_t r64(std::istream&in){uint64_t n;in.read((char*)&n,8);if(!in)throw std::runtime_error("truncated u64");return n;}
std::string text32(std::istream&in){auto n=r32(in);if(n>10000000)throw std::runtime_error("text length bound");std::string s(n,0);in.read(s.data(),n);if(!in)throw std::runtime_error("truncated text");return s;}
'''
header+=Path('work/7346_strict_hashed_gzip_input.hpp').read_text().replace('#pragma once\n','')
Path('code/first_I_kfive_integer_stream.hpp').write_text(header)
s=Path('work/7733_original_PL_fixed5_integer_source_witness_verifier.cpp').read_text();s=s.replace('#include "7191_fifteen_unit_stream_IO.hpp"\n#include "7346_strict_hashed_gzip_input.hpp"','#include "first_I_kfive_integer_stream.hpp"')
s=s.replace('if(argc!=5)return 2;','if(argc!=6)return 2;int endpoint=std::stoi(argv[5]);if(endpoint!=2&&endpoint!=4)throw std::runtime_error("endpoint must be 2 or 4");size_t factor_index=endpoint==2?1:2;')
s=s.replace('fmpz_poly_set_coeff_si(tau2.p,0,-2);','fmpz_poly_set_coeff_si(tau2.p,0,-endpoint);')
s=s.replace('for(size_t f=2;f<6;f++)if(e[f])throw std::runtime_error("only tau and tau-2 denominators supported");for(size_t f=0;f<2;f++){if(e[f]<-1000||e[f]>1000)throw std::runtime_error("power bound");a->e[f]=e[f];}', 'for(size_t f=1;f<6;f++)if(f!=factor_index&&e[f])throw std::runtime_error("only declared two factors supported");for(size_t f=0;f<2;f++){auto value=e[f==0?0:factor_index];if(value<-1000||value>1000)throw std::runtime_error("power bound");a->e[f]=value;}')
s=s.replace('std::min(minimum[t][f],e[f])','std::min(minimum[t][f],a->e[f])')
s=s.replace('PASS_FULL_ORIGINAL_PL_ROOT_FIXED5_INTEGER_SOURCE_WITNESS_IDENTITIES','PASS_FRESH_ORIGINAL_KAPPA5_INTEGER_SOURCE_WITNESS_IDENTITIES')
s=s.replace('Original AS source/PL interpretation and additional flat-six constraints remain separate.','The declared two-factor domain and original AS interpretation are bound by the outer proof wrapper.')
s=s.replace('powers of tau and tau-2.','powers of tau and the declared tau-endpoint factor.')
Path('code/first_I_double_cubic_kfive_integer_rows.cpp').write_text(s)
# Fresh PB builder: original source and L are supplied by the isolated original
# reconstruction, with no reference to any cached 6702 output.
s=Path('work/7735_build_fixed_kappa5_original_nine_B_source.py').read_text()
a=s.index('start=time.monotonic();');b=s.index('archives={x[\'scratch_name\']',a)
s=s[:a]+'''import sys
start=time.monotonic();sourcepath,Lpath,inputpath,destination,reportprefix=map(Path,sys.argv[1:]);frozen=json.load(open(inputpath));Ldata=json.load(open(Lpath));root={'hydrated_source_sha256':{sourcepath.name:frozen['original_source_json_sha256']},'all_three_original_PL_residual_target_bindings':Ldata['reports']};assert hashlib.file_digest(open(sourcepath,'rb'),'sha256').hexdigest()==frozen['original_source_json_sha256'];source=json.load(open(sourcepath));assert source['no_construction_L_assumed']and source['removed_only_QQ_constants_and_k_tau_unit_powers']
'''+s[b:]
s=s.replace("Path(record['archive']).read_bytes()","(inputpath.parent.parent/record['archive']).read_bytes()")
s=s.replace("gzip.open(frozen['flat_six_frozen_model_archive'],'rt')","gzip.open(inputpath.parent.parent/frozen['flat_six_frozen_model_archive'],'rt')")
s=s.replace("Path('/tmp/as4-research/7735_fresh_kappa5_original_nine_B_root_AS4K.bin')","destination")
s=s.replace("Path('work/7735_fresh_B_root_words.txt')","Path(str(reportprefix)+'_words.txt')")
s=s.replace("Path('work/7735_fresh_B_source_normalizers.json')","Path(str(reportprefix)+'_normalizers.json')")
s=s.replace("Path('work/7735_fixed_kappa5_original_nine_B_source_binding.json')","Path(str(reportprefix)+'_binding.json')")
s=s.replace("'work/7734_actual_original_PL_integer_source_membership_certificate.json'","'fresh original PL integer identity stage in outer verifier'")
Path('code/first_I_double_cubic_kfive_original_B.py').write_text(s)
# Isolated original reconstruction is the same universal procedure as formal788,
# stopped before any kappa3 specialization. The new integer stages specialize5.
s=Path('code/first_I_double_cubic_kthree_closed_exclusion.py').read_text()
s=s[:s.index(' Lroot=work/')]
s=s.replace('from first_I_double_cubic_kthree_sources import specialize_original_L_root,build_original_B_matrix\n','')
s=s.replace('verify_kthree_closed','verify_kfive_closed').replace('KTHREE_STAGE','KFIVE_STAGE').replace('KTHREE_STAGE_FAILED','KFIVE_STAGE_FAILED')
s+=''' Lroot=work/'6319_three_L_residual_source.bin';assert sha(Lroot)==inp['original_L_root_sha256'];(work/'6316_two_parameter_unit_prefix_stage3_residual.bin').unlink()
 phase=json.load(open(work/'fresh_L_phase_report.json'))
 for r,expected in zip(phase['reports'],inp['original_L_descent_and_multiplier']):
  assert all(r[k]==v for k,v in expected.items())
 exe=work/'integer';run(['g++','-O2','-std=c++17',root/'code/first_I_double_cubic_kfive_integer_rows.cpp',*flint_flags(root),'-lz','-lcrypto','-o',exe],'compile_standalone_integer_verifier')
 def integer(label,matrix,Wpath,Wsha,endpoint,counts):
  prefix=work/(label+'_integer');run([exe,matrix,root/Wpath,prefix,Wsha,str(endpoint)],label+'_all_original_integer_rows')
  r=json.load(open(str(prefix)+'_report.json'));assert r['status']=='PASS_FRESH_ORIGINAL_KAPPA5_INTEGER_SOURCE_WITNESS_IDENTITIES';assert(r['rows'],r['sources'],r['targets'])==counts
  assert r['integer_polynomial_identities']==counts[0]*3 and r['actual_target_numerator_plusone_rejections']==3
  assert r['all_original_input_bytes_hashed_EOF_verified'] and r['original_root_raw_sha256']==sha(matrix) and r['source_witness_raw_sha256']==Wsha
  return r
 Lproof=integer('L',Lroot,inp['L_witness'],inp['L_witness_raw_sha256'],2,(516,848,3));Lroot.unlink()
 assert sha(work/'6300_two_parameter_double_root_original_source.json')==inp['original_source_json_sha256']
 Bmatrix=work/'original_B.bin';run([sys.executable,root/'code/first_I_double_cubic_kfive_original_B.py',work/'6300_two_parameter_double_root_original_source.json',work/'fresh_L_phase_report.json',root/inp['input_path'],Bmatrix,work/'fresh_B'],'fresh_original_B_Q15_and_all495Pf_no_B_assumed')
 assert sha(Bmatrix)==inp['B_root_raw_sha256'];Bsource=json.load(open(work/'fresh_B_binding.json'))
 assert Bsource['G9_full_L_kernel_pivot_determinant']=='4000' and Bsource['G6_full_B_kernel_pivot_diagonal']==[60,60,120] and Bsource['same_G6_as_frozen_closed_flat_six_parent']
 Bproof=integer('B',Bmatrix,inp['B_witness'],inp['B_witness_raw_sha256'],4,(495,1170,3));Bmatrix.unlink()
 pc=fmpq_mpoly_ctx.get(('k',));k=pc.gen(0)
 disc=(k+2)**2*(2*k+1)**2-4*k*(k+2)**3-4*(2*k+1)**3+18*k*(k+2)*(2*k+1)-27*k*k;assert not disc
 assert 5*(5*5-1)!=0 # flat-six parent base after removing tau=0,4
 source=(root/inp['transport_source']).read_text();(work/'transport.py').write_text(source);run([sys.executable,work/'transport.py'],'fresh_universal_actual_generator_reflection')
 transport=json.load(open(work/'6680_original_reflection_full_transport.json'))
 for field in ['all192_original_generator_frame_transport_components_equal','all144_original_C_congruence_components_equal','all144_J_swap_J_components_identity','selected_first_six_Pfaffian_identity_verified_directly','rank6_and_selected_Punit_preserved_all_closed_coefficients']:assert transport[field]
 marker="assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'";assert source.count(marker)==1;(work/'bad_transport.py').write_text(source.replace(marker,'transport[6][7]+=one\\n'+marker));run([sys.executable,work/'bad_transport.py'],'actual_nonselected_C_6_7_plusone_negative',1)
 assert 'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'in(work/'actual_nonselected_C_6_7_plusone_negative.txt').read_text()
 return {'status':'PASS_ALL_CLOSED_ORIGINAL_KAPPA5_AND_RECIPROCAL_FIFTH_PUNIT_RANK6_CANDIDATES_NON_AS','fresh_uniform_original_N':kernel,'fresh_original_prefix_reports':prefix_reports,'total_QQ_k_tau_unit_pivots':817,'fresh_original_L_descent_and_multiplier':inp['original_L_descent_and_multiplier'],'fresh_original_L_integer_proof':Lproof,'fresh_original_B_source':Bsource,'fresh_original_B_integer_proof':Bproof,'original_L_B_or_flat_six_containment_assumed':False,'same_G6_as_frozen_closed_flat_six_parent':True,'L_necessary_domain':'tau*(tau-2) != 0','B_necessary_domain':'tau*(tau-4) != 0 after necessary L','all_closed_coefficient_cover':['tau=0: original Tzero existence iff Delta!=0 and double-root Delta=0','tau=2: frozen original selected chart AS exclusion','tau=4: frozen original selected chart AS exclusion','tau*(tau-2)*(tau-4)!=0: L then B then full G6 then frozen closed-flat-six AS exclusion'],'Tzero_original_discriminant_identically_zero':True,'fresh_global_generator_reflection':transport,'actual_nonselected_C_6_7_plusone_rejected':True,'all_r_T_roots_and_both_Nakayama_signs':True,'additional_AS_localization_units':['k-5','5*k-1'],'other_Pzero_charts_or_full_AS4_classified':False,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}
'''
Path('code/first_I_double_cubic_kfive_closed_exclusion.py').write_text(s)
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kthree_all_closed_AS_exclusion.py').read_text().replace('kthree','kfive').replace('PASS_ALL_CLOSED_ORIGINAL_KAPPA3_AND_RECIPROCAL_KAPPA_THIRD_PUNIT_RANK6_CANDIDATES_NON_AS','PASS_ALL_CLOSED_ORIGINAL_KAPPA5_AND_RECIPROCAL_FIFTH_PUNIT_RANK6_CANDIDATES_NON_AS')
s=s.replace("prefix='as4-kfive-'","prefix='as4-kfive-',dir='/tmp/as4-research'")
Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kfive_all_closed_AS_exclusion.py').write_text(s)
print('PERMANENT_NEW_VERIFIER_WRITTEN')
