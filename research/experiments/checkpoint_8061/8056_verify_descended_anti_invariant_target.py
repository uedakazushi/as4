from pathlib import Path
import json,gzip,hashlib,sympy as S
r,T,k,tau=S.symbols('r T k tau');x,y,t=S.symbols('x y t')
family_path='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'
descent_path='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz'
f=json.load(open(family_path));lit=json.load(gzip.open(descent_path,'rt'));target=json.load(open('work/6319_three_L_residual_targets.json'));aa,bb=lit['V_x_powers'],lit['V_t_powers']
original=[];descended=[];checks=0
for i,row in enumerate(f['linear_rows']):
 O=[S.sympify(v.replace('^','**'),locals={'x':x,'y':y,'t':t}).subs({x:(r**3+2)/r,y:(2*r**3+1)/r**2,t:T})*r**(-int(aa[j]))*T**int(bb[j])for j,v in enumerate(row)]
 record=target['reports'][i];meta=record['original_L_descent'];q=S.Rational(meta['QQ_scale']);a,b=meta['k_tau_clearing_powers'];u,v=meta['removed_r_T_unit_phase']
 D=[S.sympify(p.replace('^','**'),locals={'k':k,'tau':tau})for p in record['descended_L_coefficients']]
 for old,new in zip(O,D):
  assert S.cancel(new.subs({k:r**3,tau:T**2})-q*r**(3*a+u)*T**(2*b-v)*old)==0;checks+=1
 original.append(O);descended.append(D)
Z=[S.cancel(a+2*(2*k+1)/k*b)for a,b in zip(descended[1],descended[2])]
for j in range(12):
 assert S.cancel(Z[j].subs({k:r**3,tau:T**2})-2*r**4*(3*original[1][j]+2*(2*r**3+1)/r**2*original[2][j]))==0;checks+=1
mu=[]
for record in target['reports']:
 u=record['residual_P_times_L_unit_multiplier'];mu.append(S.Rational(u['QQ_scalar'])*k**u['k_power']*tau**u['tau_power'])
lam=(2*k+1)/(2*k*tau**3)
assert S.cancel(lam*mu[2]/mu[1]-2*(2*k+1)/k)==0
preview=json.load(open('work/8054_full31_anti_invariant_target_preview.json'));assert preview['lambda']=='(2*k+1)/(2*k*tau^3)'and not preview['combined_target_zero']
Path('work/8056_descended_anti_invariant_target_certificate.json').write_text(json.dumps(dict(status='PASS_ALL_DESCENT_AND_TARGET_UNIT_SCALING_IDENTITIES_FOR_ANTI_INVARIANT_LINEAR_COMBINATION',all_original_and_descended_linear_coefficient_identities=checks,anti_invariant='Z=3*L1+2*y*L2',descended_identity='L1desc+2*(2*k+1)/k*L2desc=2*k*r*Z_after_original_r_T_coordinate_scaling',residual_target_combination='T6001+(2*k+1)/(2*k*tau^3)*T6002',lambda_uses_only_known_units=True,input_sha256={p:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in [family_path,descent_path,'work/6319_three_L_residual_targets.json']},full31_actual_combined_target_NN=preview['combined_target_NN'],full31_combined_target_nonzero=True,original_membership_proved=False),indent=2)+'\n')
print('DESCENT_ANTI_INVARIANT_ALL_COEFFICIENTS_AND_UNIT_SCALING_PASS',checks)
