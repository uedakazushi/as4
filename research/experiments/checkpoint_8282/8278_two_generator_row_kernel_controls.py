from pathlib import Path
import json,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
a=k+7;b=t+7;P=S.Matrix([a,a,0]);Q=S.Matrix([b,0,b]);C=S.Matrix([a+b,3*a,5*b]);Z=C-P-Q;K=b*P-a*Q
T=C+K;ZT=T-P-Q;assert Z[0]==K[0]==ZT[0]==0 and ZT==Z+K
assert S.gcd(a,b)==1
proper={k:-7,t:-7};assert a.subs(proper)==b.subs(proper)==0 and all(f.subs(proper)!=0 for f in SF)
checks=0
for h in [S.Integer(1),k+t,k*t-7]:
 U=h*b;V=-h*a;assert S.expand(U*a+V*b)==0 and (U*P+V*Q-h*K).applyfunc(S.expand)==S.zeros(3,1);checks+=1
point={k:-7,t:11};assert all(f.subs(point)!=0 for f in SF)
g=k+7;Pbad=S.Matrix([g,1,0]);Qbad=S.Matrix([g*(t+7),0,1]);Tbad=(t+7)*Pbad-Qbad;Kbad=g*(t+7)*Pbad-g*Qbad
assert Kbad==g*Tbad and Kbad.subs(point)==S.zeros(3,1)and Tbad.subs(point)!=S.zeros(3,1)
Path('work/8278_two_generator_row_kernel_certificate.json').write_text(json.dumps(dict(status='PASS_EXACT_SYMPY_COPRIME_ROW_KERNEL_WITNESS_AND_NONCOPRIME_MISSING_KERNEL_COUNTEREXAMPLE',positive_kernel_checks=checks,positive_reduced_target_equals_Z_plus_K=True,nonunit_coprime_row_ideal=True,noncoprime_negative_all_S21_nonzero_point=[-7,11],no_unknown_polynomial_inverted=True,large_actual_kernel_elimination_not_implemented=True,full_classification_not_claimed=True),indent=2)+'\n');print('TWO_GENERATOR_ROW_KERNEL_CONTROLS_PASS')
