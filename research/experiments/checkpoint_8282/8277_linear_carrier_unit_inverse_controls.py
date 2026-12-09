from pathlib import Path
import sympy as S,json
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
examples=[]
actual=json.load(open('work/8202_after8_preconditioned_expanded_numerators.json'));actual_by={(r['source'],r['word']):r for r in actual['records']}
for index,(A,B,u,v) in enumerate([(k*k+k+1,13*k*k-83*k+13,S.Integer(13),S.Integer(-1)),(k*k+k+1,-S.Rational(9,2)*(k*k-k+1),S.Rational(9,2),S.Integer(1))]):
 G=S.expand(u*A+v*B);N0=A*t+B;H=(u-v*t)/G
 word=[65584,16846849][index];record=actual_by[178,word];Nactual=S.Poly.from_dict({(a,b):S.Integer(n)for a,b,n in record['N']},k,t,domain='QQ').as_expr();scale=S.cancel(Nactual/N0);assert scale.is_Rational and scale!=0
 assert S.cancel(A*H-1+v*N0/G)==0
 assert S.Poly(G,k,t,domain='QQ').total_degree()==1 and S.cancel(G/k).is_Rational
 for m in [1,2,3]:
  N1=A**m+N0*(k+t);cj=S.Integer(1);d=-(k+t);geo=sum((A*H)**r for r in range(m));weight0=H**m*d+v/G*geo
  assert S.cancel(H**m*cj*N1+weight0*N0-1)==0
  numerator,denominator=S.fraction(S.cancel(weight0));assert S.Poly(denominator,k,t,domain='QQ').degree(t)==0
  rem=S.Poly(denominator,k,t,domain='QQ')
  while rem.degree(k)>0:rem,residue=S.div(rem,S.Poly(k,k,t,domain='QQ'));assert residue.is_zero
  assert rem.total_degree()==0
 examples.append(dict(actual_component_input_raw_sha256=actual['input_raw_sha256'],source=178,word=word,actual_numerator_rational_scale=str(scale),A=str(A),B=str(B),u=str(u),v=str(v),G=str(G),H=str(H),unit_inverse_and_lifts_m1_m2_m3_exact=True))
point={k:-7,t:11};assert all(f.subs(point)!=0 for f in SF);A=k+7;N0=A*(t+k+8);assert A.subs(point)==N0.subs(point)==0
Path('work/8277_linear_carrier_unit_inverse_certificate.json').write_text(json.dumps(dict(status='PASS_EXACT_SYMPY_GLOBAL_LINEAR_CARRIER_UNIT_INVERSE_AND_SATURATION_WITNESS_LIFTS_WITH_KNOWN_DENOMINATORS',examples=examples,nonunit_gcd_negative_closed_point=[-7,11],all_S21_factors_nonzero_at_negative_point=True,new_parameter_exclusions_added=False,original_full_module_membership_or_classification_claimed=False),indent=2)+'\n');print('LINEAR_CARRIER_UNIT_INVERSE_AND_WITNESS_LIFT_CONTROLS_PASS')
