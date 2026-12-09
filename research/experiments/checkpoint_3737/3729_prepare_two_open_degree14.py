from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_two_filtration_degree14_open';base=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration.json').read_text());cmp=json.loads(Path('work/3728_three_open_comparison.json').read_text());base.update(scope='Constructed closed axis family on an invariant degree14 principal open, obtained by union of the prior degree96 open with an exact reversed-minor finite Koszul filtration. Same full isomorphism/Aut classification; no ambient exhaustion.',pivot_priority='reverse',sample_h=1,expected_alternative_x_factor_count=20,expected_alternative_x_exclusion_degree=444,expected_invariant_exclusion_degree=14,expected_remaining_q_factors=cmp['remaining_q_factors'])
for k,p in [('prior_classification_proof','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_CUBE6_CLOSED_FIVE_AS_CLASSES.tex'),('prior_classification_certificate','certificates/scalar_quarter_two_point_balanced_nondeg_form_I_cube6_closed_five_AS_classes_certificate.json')]:base[k]=p;base[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(base,ensure_ascii=False,indent=2)+'\n')
s=Path('work/3723_alternative_pivot_open.py').read_text();s=s.replace("SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration'","SLUG='"+slug+"'");s=s.replace("['family_input','family_proof','seed_filtration_input','filtration_proof']","['family_input','family_proof','seed_filtration_input','filtration_proof','prior_classification_proof','prior_classification_certificate']")
a=s.index('import importlib.util');b=s.index('result=certify',a);s=s[:a]+'from apolar_native_quadratic_filtration import certify\n'+s[b:];s=s.replace("table,int(ref['full']));norms=","table,int(ref['full']),pivot_priority=inp['pivot_priority']);norms=")
s=s.replace('assert x_factors and x_degree>0',"assert len(x_factors)==inp['expected_alternative_x_factor_count'] and x_degree==inp['expected_alternative_x_exclusion_degree']")
i=s.index('def enc8(c):');extra='''# A localization-product inverse modulo an old bad factor proves that its every root is covered by the second open.
prior=json.loads((ROOT/inp['prior_classification_certificate']).read_text());oldq=prior['remaining_invariant_exclusion_factors'];assert sum(len(v)-1 for v in oldq)==96
kept=[];removed=[];unit_records=[];common_records=[]
for j,v in enumerate(oldq):
 M=fmpq_poly([v[k//3]if k%3==0 else 0 for k in range(3*(len(v)-1)+1)]);res=fmpq_poly([1])
 for u in x_factors.values():res=(res*fmpq_poly(u))%M
 g,a,b=res.xgcd(M)
 if g.degree()==0:
  assert g==fmpq_poly([1]);iv=a%M;assert(res*iv)%M==fmpq_poly([1]);removed.append(v);unit_records.append({'old_factor_index':j,'q_factor_coefficients':v,'new_x_exclusion_product_residue':[str(c)for c in res.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
 else:kept.append(v);common_records.append({'old_factor_index':j,'gcd_coefficients':[str(c)for c in g.coeffs()]})
assert kept==inp['expected_remaining_q_factors'];assert len(kept)==6 and sum(len(v)-1 for v in kept)==inp['expected_invariant_exclusion_degree'];assert sum(len(v)-1 for v in removed)==82
assert all(v[0]for v in kept)
for qvalue in[0,sp.Rational(-343,8),sp.Rational(-125,6)]:assert all(sum(sp.Integer(c)*qvalue**j for j,c in enumerate(v))for v in kept)
''';s=s[:i]+extra+s[i:];s=s.replace('from flint import fmpz_poly','from flint import fmpz_poly,fmpq_poly')
s=s.replace("'status':'PASS_ALTERNATIVE_REVERSED_PIVOT_AXIS_FINITE_OPEN_197NORMS'","'status':'PASS_EXACT_TWO_KOSZUL_OPENS_INVARIANT_EXCEPTION_DEGREE14'");s=s.replace("'scope':'Constructed first-form x-axis family, generic h; localization gives common nonempty closed-parameter Koszul AS open. No allclosed or ambient exhaustion.'","'scope':inp['scope']");s=s.replace("'seconds':time.monotonic()-begin};report.update", "'remaining_q_exclusion_factors':kept,'invariant_exclusion_degree':14,'removed_q_degree':82,'removed_q_factor_coefficients':removed,'localization_unit_records':unit_records,'common_factor_records':common_records,'seconds':time.monotonic()-begin};report.update")
s=s.replace("expected_parent_exclusion_counts_overridden=True,",'').replace("Path('work/3723_alternative_pivot_open_certificate.json').write_text","(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text");s=s.replace("print('PASS_EXACT_AXIS_FINITE_KOSZUL_FILTRATION_197_NORMS'","print('PASS_EXACT_TWO_KOSZUL_OPENS_INVARIANT_EXCEPTION_DEGREE14'")
Path('code/verify_'+slug+'.py').write_text(s);print(slug)
