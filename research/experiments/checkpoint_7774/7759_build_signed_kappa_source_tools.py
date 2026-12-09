from pathlib import Path
import subprocess,sys
sys.path.insert(0,'code');from first_I_double_cubic_generic_necessity import flint_flags
SF='std::array<std::array<int64_t,2>,6>sf{{{{0,1}},{{-2,1}},{{-4,1}},{{(KAPPA+1)*(KAPPA+1),-KAPPA}},{{6-6*KAPPA,KAPPA+5}},{{6*KAPPA-6,5*KAPPA+1}}}};'
files={}
s=Path('work/7721_export_original_PL_root_fixed_kappa5_GF.cpp').read_text();s=s.replace('if(argc!=6)return 2;','if(argc!=7)return 2;KAPPA=std::stoll(argv[6]);if(KAPPA==0||KAPPA< -100000||KAPPA>100000)throw std::runtime_error("signed kappa admission");');s=s.replace('mm(kp[i-1],5)','mm(kp[i-1],si(KAPPA))');start=s.index('std::array<std::array<int64_t,2>,6>factors');end=s.index('std::vector<GP>sf;',start);s=s[:start]+SF.replace('>sf','>factors')+s[end:];s=s.replace('out.u64(5);','out.u64(KAPPA);');s=s.replace('for(auto f:factors){GP F;','for(auto&f:factors)if(!f[1]){if(!f[0])throw std::runtime_error("zero known factor");f={0,1};}for(auto f:factors){GP F;');files['7759_export_original_GF_signed_kappa']=s
s=Path('work/7724_export_exact_QQ_original_PL_root_fixed5.cpp').read_text();s=s.replace('if(argc!=5)return 2;','if(argc!=6)return 2;KAPPA=std::stoll(argv[5]);if(KAPPA==0||KAPPA< -100000||KAPPA>100000)throw std::runtime_error("signed kappa admission");');s=s.replace('fmpz_mul_ui(kp[k].z,kp[k-1].z,5)','fmpz_mul_si(kp[k].z,kp[k-1].z,KAPPA)');start=s.index('std::array<std::array<int64_t,2>,6>sf');end=s.index('std::vector<Poly>factors;',start);s=s[:start]+SF+'for(auto&f:sf)if(!f[1]){if(!f[0])throw std::runtime_error("zero known factor");f={0,1};}'+s[end:];s=s.replace('out.u64(5);','out.u64(KAPPA);');files['7759_export_original_QQ_signed_kappa']=s
for src,name in [('7741_pure_bounded_coefficient_image','7759_pure_bounded_coefficient_image'),('7741_pure_short_GF_profile','7759_pure_short_GF_profile'),('7741_pure_exact_QQ_short_solve','7759_pure_exact_QQ_short_solve'),('7684_reduce_exact_fixed_QQ_matrix_to_GF','7759_reduce_QQ_to_GF'),('7699_verify_exact_QQ_source_witnesses','7759_verify_QQ_identities'),('7667_fixed_GF_source_image_weak_popov','7759_GF_source_image'),('7672_extract_fixed_GF_known_unit_witness','7759_extract_GF_witness')]:
 s=Path('work/'+src+'.cpp').read_text()
 if src.startswith('7741_pure_exact'):
  s=s.replace('if(!n_is_prime(PRIME)||r64(pi)!=5)','KAPPA=int64_t(r64(pi));if(!n_is_prime(PRIME))').replace('r64(mi)!=5','int64_t(r64(mi))!=KAPPA')
 elif src.startswith('7699_verify'):
  s=s.replace('||r64(wi)!=5','');s=s.replace('throw std::runtime_error("QQ witness v7");','throw std::runtime_error("QQ witness v7");KAPPA=int64_t(r64(wi));');s=s.replace('r64(mi)!=5','int64_t(r64(mi))!=KAPPA')
 elif src.startswith('7684'):
  s=s.replace('||r64(in)!=5','').replace('throw std::runtime_error("exact QQ fixed kappa5 v5");','throw std::runtime_error("exact QQ v5");KAPPA=int64_t(r64(in));')
 elif src.startswith('7741'):
  s=s.replace('if(r64(in)!=5||!n_is_prime(PRIME))','KAPPA=int64_t(r64(in));if(!n_is_prime(PRIME))').replace('r64(bi)!=5','int64_t(r64(bi))!=KAPPA')
 else:s=s.replace('KAPPA!=5||','')
 s=s.replace('.u64(5);','.u64(KAPPA);');files[name]=s
# Literal QQ filter: multiply all targets by tau(tau-2). The matrix records its
# signed specialization, and no coefficient re-specialization happens here.
s=Path('work/7742_QQ_coordinate_filter_tau_tau4_all_targets.cpp').read_text();s=s.replace('||r64(in)!=5','').replace('throw std::runtime_error("exact QQ fixed5 v5");','throw std::runtime_error("exact QQ v5");int64_t KAPPA=int64_t(r64(in));');s=s.replace('sf[4]!=-4||sf[5]!=1','sf[2]!=-2||sf[3]!=1').replace('scale[2]','scale[1]').replace('out.u64(5);','out.u64(KAPPA);').replace('fmpz_poly_scalar_mul_si(shift1,shift1,4)','fmpz_poly_scalar_mul_si(shift1,shift1,2)');files['7759_QQ_filter_tau_tau2_all_targets']=s
for name,s in files.items():
 # Every report states the actual signed parameter. Status labels are also
 # changed so copied historical names cannot suggest kappa5 was evaluated.
 s=s.replace('\\"specialization_kappa\\":5,','\\"specialization_kappa\\":\"<<KAPPA<<\",').replace('KAPPA5','SIGNED_KAPPA').replace('FIXED5','SIGNED_KAPPA').replace('fixed5','signed_kappa').replace('TAU_MINUS4','TAU_MINUS2').replace('exponents0and2','exponents0and1')
 Path('work/'+name+'.cpp').write_text(s)
 with open('work/'+name+'_compile.txt','w')as log:subprocess.run(['g++','-O2','-std=c++17','work/'+name+'.cpp',*flint_flags(Path.cwd()),'-lz','-lcrypto','-o','work/'+name],stdout=log,stderr=subprocess.STDOUT,check=True)
 print('SIGNED_KAPPA_TOOL_COMPILED',name,flush=True)
