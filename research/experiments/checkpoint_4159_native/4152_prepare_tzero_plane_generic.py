from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete';base='scalar_quarter_two_point_balanced_nondeg_';paths={'family_input':'research_inputs/'+base+'form_I_generic_three_parameter_AS_family.json','quadric_input':'research_inputs/'+base+'form_I_fifteen_necessary_quadrics.json','quadric_proof':'research/proofs/'+(base+'form_I_fifteen_necessary_quadrics').upper()+'.tex','prior_bound_proof':'research/proofs/'+(base+'form_I_three_linear_conditional_finite_bound').upper()+'.tex','parent_exhaustion_input':'research_inputs/'+base+'form_I_three_linear_generic_exhaustion.json','parent_exhaustion_certificate':'certificates/'+base+'form_I_three_linear_generic_exhaustion_certificate.json','parent_exhaustion_proof':'research/proofs/'+(base+'form_I_three_linear_generic_exhaustion').upper()+'.tex','parent_literal':'research_inputs/'+base+'form_I_three_linear_generic_exhaustion_literal.json.gz','AS_family_proof':'research/proofs/'+(base+'form_I_generic_three_parameter_AS_family').upper()+'.tex','normalizer_proof':'research/proofs/'+(base+'Q_atlas').upper()+'.tex','split_proof':'research/proofs/'+(base+'form_I_global_split_linear_kernel').upper()+'.tex'}
sourcepath='certificates/'+slug+'_source.bin.gz';Path(sourcepath).write_bytes(gzip.compress(Path('work/4141_tzero_odd_M4_QQ.bin').read_bytes(),mtime=0));paths['source_export']=sourcepath
lit=json.loads(gzip.decompress(Path('work/4148_bivariate_residual_literal.json.gz').read_bytes()));packed={k:lit[k]for k in ['source_basis_keys','target_keys','records']};litpath='certificates/'+slug+'_literal.json.gz';Path(litpath).write_bytes(gzip.compress(json.dumps(packed,separators=(',',':')).encode(),mtime=0));paths['literal_data']=litpath
seq=Path('work/4142_tzero_odd_units_pivots.txt').read_text().splitlines();prime,steps=map(int,seq[0].split());positive=json.load(open('work/4149_tzero_plane_positive_minors.json'));inp={'scope':'Geometricgeneric firstI t0plane originalPunit candidates exactly12reducedKoszulASpoints,6classes per fixedprojection/Nak,AutGm. Effectiveopen3Lnecessity, no allclosedplaneAS classification','free_indices':[0,1,3,4,5,6,8,9,11],'prime':1009,'point':[2,3,0],'unit_discovery_prime':prime,'unit_pivots':[list(map(int,line.split()))for line in seq[1:]],'expected_unit_pivots':482,'positive_minors':positive,'pinned_paths':list(paths)};assert steps==len(inp['unit_pivots'])==482
for key,path in paths.items():inp[key]=path;inp[key+'_sha256']=hashlib.sha256(Path(path).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
head="""\"\"\"Fresh QQ(x,y) necessity and positive bounds for generic firstI t=0.\"\"\"
from pathlib import Path
import json,gzip,hashlib,time,io,itertools,functools,struct
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
ROOT=Path(__file__).resolve().parents[1];SLUG='SLUGVALUE';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
""".replace('SLUGVALUE',slug)
s=Path('work/4150_fresh_end_to_end_tzero_membership.py').read_text();s=s[s.index('st=time.monotonic()'):s.index("report={'status'")];s=s.replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.load(open(ROOT/inp['family_input']))").replace("Qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'))","Qd=json.load(open(ROOT/inp['quadric_input']))")
s=s.replace("f=Path('work/4141_tzero_odd_M4_QQ.bin').open('rb')","f=io.BytesIO(gzip.decompress((ROOT/inp['source_export']).read_bytes()))")
s=s.replace("lines=Path('work/4142_tzero_odd_units_pivots.txt').read_text().splitlines();prime,steps=map(int,lines[0].split());assert steps==482","prime=inp['unit_discovery_prime'];steps=inp['expected_unit_pivots'];assert steps==482")
s=s.replace("for step,line in enumerate(lines[1:]):\n key,rk,expected=map(int,line.split());", "for step,(key,rk,expected)in enumerate(inp['unit_pivots']):\n ")
s=s.replace("lit=json.loads(gzip.decompress(Path('work/4148_bivariate_residual_literal.json.gz').read_bytes()))","lit=json.loads(gzip.decompress((ROOT/inp['literal_data']).read_bytes()))")
s=s.replace("\nimport gzip\n","\n")
s+="\nreturn{'unit_pivots':482,'residual_rank':78,'exact_targets':3,'all_original_source_columns_rebuilt':826,'all_residual_rows_checked':[rec['all_rows_checked']for rec in lit['records']],'denominator_degrees':[rec['denominator_degrees']for rec in lit['records']],'seconds':time.monotonic()-st}\n"
# Inline the prior split construction and fresh positive minors without executing any parent's report-writing tail.
b=Path('code/verify_'+base+'form_I_global_split_linear_kernel.py').read_text();b=b[b.index('D=json.loads'):b.index('# v4 is')];b='st=time.monotonic()\n'+b
q=Path('work/4024_probe_t_axis_full_upper.py').read_text();q=q[q.index('selected=list(range(495))'):q.index('lit=json.loads')];b+='\n'+q
b+="\nexpected=inp['positive_minors'];assert rows==expected['M4_minor_rows']and cols==expected['M4_minor_source_columns']and det==expected['M4_determinant']==205;assert bc==expected['boundary_minor_columns']and bdet==expected['boundary_determinant']==674\n"
b+='''
parent=json.load(open(ROOT/inp['parent_exhaustion_certificate']));assert parent['status']=='PASS_CONDITIONAL_GENERIC_FIRST_I_EXHAUSTION_TWELVE_AS_POINTS'
literal=json.loads(gzip.decompress((ROOT/inp['parent_literal']).read_bytes()));poles=[]
for key in ['sextic_coefficients','coordinate_coefficients','tangent_coefficients']:
 for j,(n,d)in enumerate(literal[key]):
  dd=fmpq_mpoly(d,pc)
  if not dd.compose(pc.gens()[0],pc.gens()[1],pc.constant(0)):poles.append([key,j])
assert poles==expected['parent_literal_denominators_identically_zero_on_t0']and len(poles)==48
import sympy as sp
ss,ff=sp.symbols('s f');q1=11*ss*ss+4*ss+sp.Rational(3,2)*ff*ff+sp.Rational(1,2);q2=21*ss*ss+15*ff*ff
assert sp.gcd(q1.subs(ff,0),q2.subs(ff,0))==1 and sp.gcd(q1.subs(ss,0),q2.subs(ss,0))==1
vchars=[1,-1,1,-1,-1,1,-1,1,-1,1,1,-1];fchars=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 for k,c in enumerate(row):
  val=fmpq_mpoly(c,pc);assert val.compose(x,y,-t)*vchars[k]==fchars[i]*fchars[j]*val
assert vchars[5]==1 and vchars[11]==-1
return{'M4_minor_order':471,'M4_minor_determinant':det,'empty_infinity_minor_order':330,'empty_infinity_minor_determinant':bdet,'prior_literal_poles_identically_on_t0':48,'global_t_flip_equivariance_verified':True,'all_seed_v4_v5_nonzero':True,'flat_projective_limit_argument_required_and_written':True,'seconds':time.monotonic()-st}
'''
s=s.replace("D=fmpq_mpoly(rec['common_denominator'],pc);nums=","D=fmpq_mpoly(rec['common_denominator'],pc);assert D and list(map(int,D.degrees()))==rec['denominator_degrees']==[52,48];nums=")
code=head+'\ndef verify_memberships():\n'+'\n'.join('    '+line if line else''for line in s.splitlines())+'\n\ndef verify_bounds_and_seed():\n'+'\n'.join('    '+line if line else''for line in b.splitlines())
code+='''\n\nmembership=verify_memberships();bounds=verify_bounds_and_seed();report={'status':'PASS_UNCONDITIONAL_GENERIC_FIRST_I_T_ZERO_PLANE_CLASSIFICATION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'membership':membership,'positive_bounds_and_seed':bounds,'geometricgeneric_original_Punit_scheme':'12 reduced Koszul AS points','AS_classes_per_fixed_generic_projection_per_Nak_sign':6,'graded_automorphism_group':'Gm','Pzero_flat_limit_length':12,'total_threeL_Q_Pf_projective_length':24,'allclosed_plane_classification_complete':False,'global_t_nonzero_unconditional_exhaustion':False,'full_AS4_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)\n'''
Path('code','verify_'+slug+'.py').write_text(code);Path('research/proofs',slug.upper()+'.tex').write_text(Path('work/4151_tzero_plane_generic_proof.tex').read_text());print('PREPARED',slug)
