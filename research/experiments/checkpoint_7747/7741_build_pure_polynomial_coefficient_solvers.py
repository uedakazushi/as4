from pathlib import Path
import re
specs=[('work/7736_bounded_source_coefficient_image.cpp','work/7741_pure_bounded_coefficient_image.cpp'),('work/7736_short_GF_profile.cpp','work/7741_pure_short_GF_profile.cpp'),('work/7736_exact_QQ_short_source_solve.cpp','work/7741_pure_exact_QQ_short_solve.cpp')]
for source,target in specs:
 s=Path(source).read_text()
 if 'exact_QQ' in source:
  s,n=re.subn(r'if\(j==ns\+1\)\{Poly F;fmpq_poly_set_coeff_si\(F.p,0,-2\);fmpq_poly_set_coeff_si\(F.p,1,1\);p=ExactQQ::mul\(p,F\);\}','',s);assert n==1
  assert 'rank>3000' in s;s=s.replace('rank>3000','rank>5000||uint64_t(rank)*rank*64>uint64_t(1800)*1024*1024')
 else:
  s,n=re.subn(r'if\(t==1\)\{GP S;nmod_poly_set_coeff_ui\(S.p,0,PRIME-2\);nmod_poly_set_coeff_ui\(S.p,1,1\);F=multiply\(F,S\);\}','',s);assert n==1
 s=s.replace('if(t==1)e[1]=-1;','').replace('second_target_multiplied_by_tau_minus2\\\":true','second_target_multiplied_by_tau_minus2\\\":false');Path(target).write_text(s)
