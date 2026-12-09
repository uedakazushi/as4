from pathlib import Path
import subprocess,sys
sys.path.insert(0,'code');from first_I_double_cubic_generic_necessity import flint_flags
s=Path('code/first_I_double_cubic_kfive_original_B.py').read_text().replace('map(Path,sys.argv[1:])','map(Path,sys.argv[1:6])').replace('start=time.monotonic();','start=time.monotonic();K=int(sys.argv[6]);assert K!=0;')
s=s.replace('5**int(e[n])','K**int(e[n])').replace('5**int(e[0])','K**int(e[0])').replace('==5*W[i]','==K*W[i]').replace('w5.constant(4000)','w5.constant(32*K**3)').replace('==5*V[i]','==K*V[i]').replace('[60,60,120]','[12*K,12*K,24*K]').replace('specialization_kappa=5','specialization_kappa=K').replace("G9_full_L_kernel_pivot_determinant='4000'","G9_full_L_kernel_pivot_determinant=str(32*K**3)").replace('scaled_by5','scaled_by_kappa').replace('KAPPA5','SIGNED_KAPPA').replace('fixed_kappa5','signed_kappa').replace("'fresh original PL integer identity stage in outer verifier'","'CONDITIONAL source construction: L definitions supplied; original L necessity requires independent proof'")
Path('work/7763_build_signed_original_nine_B_source.py').write_text(s)
s=Path('code/first_I_double_cubic_kfive_integer_rows.cpp').read_text().replace('if(argc!=6)return 2;','if(argc!=7)return 2;int64_t KAPPA=std::stoll(argv[6]);if(KAPPA==0||KAPPA< -100000||KAPPA>100000)throw std::runtime_error("signed kappa admission");').replace('r64(wi)!=5','int64_t(r64(wi))!=KAPPA').replace('fmpz_mul_ui(kp[i].z,kp[i-1].z,5)','fmpz_mul_si(kp[i].z,kp[i-1].z,KAPPA)')
s=s.replace('{{36,-5}},{{-24,10}},{{24,26}}','{{(KAPPA+1)*(KAPPA+1),-KAPPA}},{{6-6*KAPPA,KAPPA+5}},{{6*KAPPA-6,5*KAPPA+1}}')
s=s.replace('\\"specialization_kappa\\":5,','\\"specialization_kappa\\":\"<<KAPPA<<\",').replace('#include "first_I_kfive_integer_stream.hpp"','#include "../code/first_I_kfive_integer_stream.hpp"').replace('KAPPA5','SIGNED_KAPPA').replace('fixed5','signed_kappa')
Path('work/7763_original_signed_kappa_integer_verifier.cpp').write_text(s)
with open('work/7763_integer_compile.txt','w')as f:subprocess.run(['g++','-O2','-std=c++17','work/7763_original_signed_kappa_integer_verifier.cpp',*flint_flags(Path.cwd()),'-lz','-lcrypto','-o','work/7763_original_signed_kappa_integer_verifier'],stdout=f,stderr=subprocess.STDOUT,check=True)
print('SIGNED_ORIGINAL_B_AND_INTEGER_VERIFIER_READY')
