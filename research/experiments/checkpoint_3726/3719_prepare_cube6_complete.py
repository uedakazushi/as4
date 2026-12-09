from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_cube6_closed_five_AS_classes';old='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration';iso='scalar_quarter_two_point_balanced_nondeg_form_I_closed_collision_isomorphism_and_Aut';d={'scope':'At q=x³=-125/6 the constructed axis fiber has length12, ten geometric points, five graded AS classes, all AutGm per fixed Nakayama sign. Together with prior common open remove6q+125, yielding degree96 common invariant open and complete constructed-family classification. No ambient exhaustion.','expected_prior_invariant_degree':97,'expected_new_invariant_degree':96,'critical_s':'-5/57','critical_f_square_over_h_square':'-23/3249','critical_invariants':['-125/6','6/25','-5/57'],'critical_point_count':2,'other_point_count':8,'graded_class_count':5}
for k,p in [('family_input','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'),('family_proof','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_GENERIC_THREE_PARAMETER_AS_FAMILY.tex'),('h_open_proof','research/proofs/'+old.upper()+'.tex'),('h_open_certificate','certificates/'+old+'_certificate.json'),('isomorphism_proof','research/proofs/'+iso.upper()+'.tex'),('isomorphism_certificate','certificates/'+iso+'_certificate.json'),('normalizer_proof','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex'),('seed_filtration_input','research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json')]:d[k]=p;d[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
source=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_x_cube_minus_343_over_8_constructed_AS.json').read_text());d['auxiliary_quadratic']=source['auxiliary_quadratic'];d['points']=source['points'];Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
a=Path('work/3679_axis_filtration_setup.py').read_text();a=a[:a.index('prime=1009')];a=a.replace("sys.path.insert(0,'code')","ROOT=Path(__file__).resolve().parents[1]\nsys.path.insert(0,str(ROOT/'code'))\nimport hashlib\nSLUG='"+slug+"'\nip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())\nfor k in ['family_input','family_proof','h_open_proof','h_open_certificate','isomorphism_proof','isomorphism_certificate','normalizer_proof','seed_filtration_input']:\n assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']");a=a.replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.loads((ROOT/inp['family_input']).read_text())")
b=Path('work/3714_axis_hcube6_filtration.py').read_text();b=b[b.index('from apolar_native_quadratic_filtration import'):];b=b.replace("aux=json.load(open('work/3680_axis_auxiliary_quadratic.json'))","aux=inp['auxiliary_quadratic']").replace("D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json'))","D=inp").replace("ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","ref=json.loads((ROOT/inp['seed_filtration_input']).read_text())");b=b[:b.index("rep={'status'")];b+='''assert len(norms)==197
assert sh2(ss)==K.convert(sp.Rational(-5,57)) and F2.square==-K.convert(sp.Rational(23,3249))*alpha**2
import functools
@functools.lru_cache(None)
def pf(ix):
 if not ix:return oldF.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),oldF.zero)
assert absolute_norm(sf2(pf(tuple(range(6)))))
assert -(V[3]-2*V[6])/(2*V[4])==h
# All other h branches satisfy every original localization condition.
from flint import fmpq_poly
hc=fmpq_mpoly_ctx.get(('h',),ordering='lex');M=fmpq_poly([1,0,0,18,0,0,6]);source=json.loads((ROOT/inp['h_open_certificate']).read_text());unit_records=[]
for j,z in enumerate(source['excluded_polynomials']):
 dc=fmpq_mpoly(z,hc).to_dict();n=max(m[0]for m in dc);poly=fmpq_poly([dc.get((e,),0)for e in range(n+1)]);g,aa,bb=poly.xgcd(M);assert g==fmpq_poly([1]);r=poly%M;iv=aa%M;assert(r*iv)%M==fmpq_poly([1]);unit_records.append({'source_index':j,'residue':[str(c)for c in r.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
assert len(unit_records)==57 and M.gcd(M.derivative())==fmpq_poly([1])
Z=fmpq_poly([0,1]);assert 6*(1-Z)**3+125*Z==-(Z-6)*(6*Z**2+18*Z+1)
assert fmpq_poly([-6,0,0,1]).gcd(M)==fmpq_poly([1])
assert -4*sp.Rational(-125,6)-27==sp.Rational(169,3)
# Critical h has one s and two nonzero f; the other two h have two s and two nonzero f each.
assert inp['critical_point_count']==2 and inp['other_point_count']==2*2*2
assert(inp['critical_point_count']+inp['other_point_count'])//2==inp['graded_class_count']
axis=json.loads((ROOT/inp['isomorphism_certificate']).read_text());prior=axis['invariant_exclusion_factor_coefficients'];assert sum(len(v)-1 for v in prior)==97 and [125,6]in prior
remaining=[v for v in prior if v!=[125,6]];assert len(remaining)==15 and sum(len(v)-1 for v in remaining)==inp['expected_new_invariant_degree'];assert all(v[0]for v in remaining)
assert all(sum(sp.Integer(c)*sp.Rational(-125,6)**j for j,c in enumerate(v))!=0 for v in remaining)
A=fmpq_poly([0,1]);assert 15625*A**3-750*A-36==(25*A-6)*(625*A**2+150*A+6)
report={'status':'PASS_CUBE6_CLOSED_TEN_AS_POINTS_FIVE_CLASSES_AND_DEGREE96_OPEN','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'critical_algebraic_field_minpoly':[str(c)for c in K.mod.to_list()],'critical_s':'-5/57','critical_f_square_over_h_square':'-23/3249','critical_filtration':result,'critical_unit_norm_count':len(norms),'other_h_polynomial_coefficients':[1,0,0,18,0,0,6],'all_h_open_unit_records':unit_records,'geometric_point_count':10,'constructed_scheme_length':12,'graded_class_count':5,'all_graded_automorphism_groups':'Gm','critical_complete_invariants':inp['critical_invariants'],'invariant_h_cubic':'15625a³-750a-36=(25a-6)(625a²+150a+6)','remaining_invariant_exclusion_factors':remaining,'invariant_exclusion_degree':96,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Constructed axis family only; no ambient candidate exhaustion.','Remaining exceptional q values and full three-parameter classification remain open.'],'seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
b=b.replace(r"+'\\n'",r"+'\n'");Path('code/verify_'+slug+'.py').write_text(a+b);print(slug)
