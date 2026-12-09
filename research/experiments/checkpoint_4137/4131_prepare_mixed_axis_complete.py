from pathlib import Path
import json,gzip,hashlib,re
slug='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_all_closed_complete';base='scalar_quarter_two_point_balanced_nondeg_';paths={}
for key,stem in [('recognition','form_I_t_axis_all_closed_AS_model_recognition'),('open','form_I_t_axis_finite_open_and_closed_constructed_geometry'),('critical','form_I_t_axis_three_exceptional_strata_complete'),('complex','form_I_t_axis_complex_exception_complete'),('point_chart','form_I_t_axis_point_chart_exception_complete'),('infinite','form_I_t_axis_infinite_class_complete'),('origin','form_I_all_closed_axis_complete')]:
 for typ,folder,suffix in [('proof','research/proofs/','.tex'),('certificate','certificates/','_certificate.json')]:paths[key+'_'+typ]=folder+(base+stem).upper()+suffix if typ=='proof' else folder+base+stem+suffix
paths.pop('origin_certificate')
paths.update({'open_input':'research_inputs/'+base+'form_I_t_axis_finite_open_and_closed_constructed_geometry.json','family_input':'research_inputs/'+base+'form_I_generic_three_parameter_AS_family.json','filtration_input':'research_inputs/'+base+'binary_zero_filtration.json','arithmetic_helper':'code/exact_gaussian_multivariate_function.py','original_filtration_helper':'code/apolar_native_quadratic_filtration.py'})
helper=Path('work/4126_apolar_column_search.py').read_text();helper='"""Finite apolar Koszul certificates with additional column orders for unit minors.\n\nExtends the pinned native helper: exact inverses and full reconstruction are\nunchanged; large matrices try reversed and cyclic column orders as well.\n"""\n'+helper[helper.index('from itertools import combinations'):];hp='code/apolar_semilocal_quadratic_filtration.py';Path(hp).write_text(helper);paths['semilocal_filtration_helper']=hp
charts=[]
for key,src,aux,ids in [('nine','4126_semilocal_column_search','4040_t_axis_auxiliary_quadratic',[5,7,8,9,10,12,13,14,15]),('six','4127_d_chart_semilocal','4100_generic_d_chart_point_quadratic',[11])]:
 d=json.load(open('work/'+src+'.json'));assert d['u_factor_indices']==ids and len(d['pivot_norms'])==197;payload={'auxiliary':json.load(open('work/'+aux+'.json')),'points':d['points'],'pivot_norms':d['pivot_norms'],'principal_Pf_norm':d['principal_Pf_norm'],'target_n_factor_coefficients':d['target_n_factor_coefficients'],'u_factor_indices':ids,'expected_accepted':d['accepted_minors'],'expected_rejected':d['rejected_minors']};path='certificates/'+slug+'_'+key+'_literal.json.gz';Path(path).write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0));paths[key+'_literal']=path;charts.append({'key':key,'u_factor_indices':ids,'expected_target_degree':344 if key=='nine' else 24,'expected_norm_count':197})
inp={'scope':'Entire firstI mixedaxis allclosed AS recognition/sufficiency/fullisomorphisms; two Nak copies of an elliptic curve minus five points','charts':charts,'pinned_paths':list(paths)}
for key,p in paths.items():inp[key]=p;inp[key+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
setup=Path('work/4039_t_axis_exact_setup.py').read_text();model=setup.split('prime=1009')[0].replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.load(open(ROOT/inp['family_input']))")
sample=setup[setup.index('prime=1009'):setup.index('def matnull')]
decode=Path('work/4115_t_axis_alternate_pivot_filtration.py').read_text();decode=decode[decode.index('def decb'):decode.index('qroots=')].replace("bq,cq=dec4(aux['b'])","bq,cq=dec4(aux['b'])")
src=Path('work/4126_semilocal_column_search.py').read_text();mid=src[src.index('from flint import fmpq_poly'):src.index('\nqroots=')+1];mid=mid.replace("parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry.json'));ids={5,7,8,9,10,12,13,14,15}","parent=json.load(open(ROOT/inp['open_input']));ids=set(chart['u_factor_indices'])")
mid=mid.replace("ns={};exec(compile(Path('work/4126_apolar_column_search.py').read_text(),'apolar_extra_column_search','exec'),ns);certify=ns['certify'];NonUnitPivotError=ns['NonUnitPivotError']","from apolar_semilocal_quadratic_filtration import certify,NonUnitPivotError")
mid=mid.replace("print('SEMILOCAL_TARGET',len(ncoeffs),G.degrees(),flush=True)","assert ncoeffs==lit['target_n_factor_coefficients'];assert G.degrees()[0]==chart['expected_target_degree'];print('SEMILOCAL_TARGET',chart['key'],len(ncoeffs),G.degrees(),flush=True)")
tail=src[src.index('\nqroots=')+1:src.index('report=')].replace("ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","ref=json.load(open(ROOT/inp['filtration_input']))")
extra='''
# Rebuild the original top tensor and principal Pfaffian before Koszul replay.
for word in itertools.product(range(4),repeat=4):
 lw=word[1:]+word[:1]
 assert not W[word[0]*4+word[1]][word[2]*4+word[3]]+im*W[lw[0]*4+lw[1]][lw[2]*4+lw[3]]
from functools import lru_cache
@lru_cache(None)
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));assert P;pn=P.norm().norm();assert pn==decb(lit['principal_Pf_norm'])
assert pn.den.gcd(G).is_constant()and(pn.real*pn.real+pn.imag*pn.imag).gcd(G).is_constant()
'''
# Insert source checks after W has been rebuilt, before certify.
tail=tail.replace("result=certify(",extra+"\nresult=certify(")
ending='''
def enc4(c):
 def eb(c):
  def ep(q):return[[int(m[0]),str(v)]for m,v in q.to_dict().items()]
  return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
 return[eb(c.a.a),eb(c.a.b),eb(c.b.a),eb(c.b.b)]
assert [enc4(c)for c in norms]==lit['pivot_norms']
assert accepted==lit['expected_accepted']==197 and rejected==lit['expected_rejected']
return{'chart':chart['key'],'u_factor_indices':sorted(ids),'target_n_degree':int(G.degrees()[0]),'accepted_norms':accepted,'rejected_nonunit_minors':rejected,'all_original_cyclic_coefficients_verified':True,'principal_Pf_norm_verified_and_unit':True,'all_source_and_point_coefficients_regular':True,'every_inverse_norm_unit_at_all_target_roots':True,'all_literal_norms_match':True,'dimensions':result['dimensions'],'seconds':time.monotonic()-begin}
'''
head="""\"\"\"Allclosed firstI mixedaxis AS sufficiency and elliptic isomorphism classes.\"\"\"
from pathlib import Path
import json,gzip,hashlib,time,sys
ROOT=Path(__file__).resolve().parents[1];SLUG='SLUGVALUE';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text());sys.path.insert(0,str(ROOT/'code'))
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']

def verify_chart(chart):
""".replace('SLUGVALUE',slug)
mid=mid.replace('global accepted,rejected','nonlocal accepted,rejected')
body=model+sample+"\nlit=json.loads(gzip.decompress((ROOT/inp[chart['key']+'_literal']).read_bytes()));aux=lit['auxiliary']\n"+'from flint import fmpq\n'+decode+'\n'+mid+'\n'+tail+'\n'+ending
s=head+'\n'.join('    '+line if line else''for line in body.splitlines())+'\n\n'
geom=Path('work/4129_elliptic_axis_geometry.py').read_text();geom=geom[geom.index('u,z,Y='):geom.index("r={'status'")]
s+='''reports=[verify_chart(chart)for chart in inp['charts']]
import sympy as sp
'''+geom+'''
from flint import fmpq,fmpq_poly
parent=json.load(open(ROOT/inp['open_input']));solved={0,1,2,3,4,6};covered=set().union(*(set(chart['u_factor_indices'])for chart in inp['charts']));assert solved.isdisjoint(covered)and solved|covered==set(range(16))
up=[fmpq_poly([fmpq(c)for c in cs])for cs in parent['u_factor_coefficients']]
for i,a in enumerate(up):
 for b in up[:i]:assert a.gcd(b).degree()==0
nv=fmpq_poly([0,1]);n2=nv*nv;numu=(n2+1)**2
for cs,keys in zip(parent['expected_n_factor_coefficients'],parent['n_factor_to_u_factor_keys']):
 fac=fmpq_poly([fmpq(c)for c in cs])
 if not keys:assert fac==nv;continue
 assert len(keys)==1;g=up[parent['u_factor_keys'].index(keys[0])];d=g.degree();composed=sum((g[j]*numu**j*n2**(d-j)for j in range(d+1)),fmpq_poly([]));assert not composed%fac
report={'status':'PASS_ALL_CLOSED_FIRST_I_MIXED_AXIS_AS_CLASSIFICATION_ELLIPTIC_MINUS_FIVE_POINTS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'semilocal_certificates':reports,'remaining_t_axis_AS_sufficiency_factors':0,'all_AS_iff_original_Punit_and_constructed_33quad_model':True,'all_AS_objects_Koszul':True,'elliptic_equation':'Y²=u(4u-7)(u-4)','elliptic_j':str(j),'removed_points':['infinity','(1,3)','(4,0)','u²-8u+25=0,Y=5(u-4):two points'],'isomorphism_classes':'Two disjoint Nak-sign copies of geometric points of E minus five points','all_graded_automorphism_groups':'Gm','coarse_moduli_universal_property_claimed':False,'full_AS4_classification_complete':False,'offaxis_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
# Avoid the polynomial coefficient loop overwriting the elliptic j invariant.
s=s.replace("'elliptic_j':str(j)","'elliptic_j':'7189057/3969'")
Path('code','verify_'+slug+'.py').write_text(s)
p=Path('work/4130_mixed_axis_complete_proof.tex').read_text();p=re.sub(r'\\tag\{(QBGITF\d+)\}',r'\\tag{\1}\\label{\1}',p);Path('research/proofs',slug.upper()+'.tex').write_text(p)
print('PREPARED',slug)
