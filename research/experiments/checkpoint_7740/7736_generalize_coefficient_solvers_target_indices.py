from pathlib import Path
specs=[('work/7704_unprojected144_bounded_polynomial_source_image.cpp','work/7736_bounded_source_coefficient_image.cpp'),('work/7709_bounded_GF_profile_and_short_witness.cpp','work/7736_short_GF_profile.cpp'),('work/7711_solve_exact_QQ_bounded_source_witness.cpp','work/7736_exact_QQ_short_source_solve.cpp')]
for source,target in specs:
 s=Path(source).read_text();count=s.count('keys[ns+t]==6001')+s.count('keys[j]==6001');assert count>0;s=s.replace('keys[ns+t]==6001','t==1').replace('keys[j]==6001','j==ns+1').replace('target6001_multiplied_by_tau_minus2','second_target_multiplied_by_tau_minus2');Path(target).write_text(s)
