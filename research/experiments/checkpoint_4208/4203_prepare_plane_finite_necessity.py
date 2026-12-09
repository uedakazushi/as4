from pathlib import Path
import json,gzip,hashlib,textwrap
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_finite_necessity_exceptions'
parent='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json';old=json.load(open(parent));Q=json.load(open(old['quadric_input']));pins={'parent_input':parent,'parent_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.py','parent_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete_certificate.json','axis_necessity_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_X_AXIS_ALL_CLOSED_THREE_LINEAR_NECESSITIES.tex','axis_necessity_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_all_closed_three_linear_necessities_certificate.json','reflection_input':Q['parent_six_input'],'literal_data':'certificates/'+SLUG+'_literal.json.gz','bezout_data':'research_inputs/'+SLUG+'_bezout.json'}
Path(pins['literal_data']).write_bytes(Path('work/4201_xy_one_parent_residual_verified.literal.json.gz').read_bytes());Path(pins['bezout_data']).write_bytes(Path('work/4202_xy_one_reciprocal_bezout.json').read_bytes())
factors=json.load(open('work/4187_tzero_necessity_denominator_locus.json'));H=next(f['polynomial']for f in factors['records'][0]['factors']if f['terms']==561)
new={'scope':'All closed t=0,xy=1 original Punit rank-six candidates satisfy three linear conditions. On the full t=0 plane, every AS candidate satisfies them outside an explicit finite set; AS sufficiency and exhaustion on special strata remain open.','pinned_paths':list(pins),'plane_factor_H':H,'expected_H_bidegree':[48,44],'expected_H_terms':561,'expected_residual_basis':73,'expected_residual_rows':167,'expected_unit_pivots':482}
for key,path in pins.items():new[key]=path;new[key+'_sha256']=hashlib.sha256(Path(path).read_bytes()).hexdigest()
Path('research_inputs/'+SLUG+'.json').write_text(json.dumps(new,ensure_ascii=False,indent=2)+'\n')
src=Path(pins['parent_verifier']).read_text();body=textwrap.dedent(src.split('def verify_memberships():\n',1)[1].split('    lit=json.loads',1)[0]);conv=Path('work/4198_xy_one_parent_unit_basis.py').read_text().split('# Apply y=1/x',1)[1].split('cols=converted;',1)[0].split('\n',1)[1]
head='''"""Fresh original QQ proof of allclosed xy=1 necessity and finite plane exception locus."""
from pathlib import Path
import json,gzip,hashlib,time,io,itertools,functools,struct,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,nmod_mpoly_ctx,nmod_mat
ROOT=Path(__file__).resolve().parents[1]
SLUG='''+repr(SLUG)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');newinp=json.loads(ip.read_text())
for key in newinp['pinned_paths']:assert hashlib.sha256((ROOT/newinp[key]).read_bytes()).hexdigest()==newinp[key+'_sha256']
inp=json.loads((ROOT/newinp['parent_input']).read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
assert json.loads((ROOT/newinp['parent_certificate']).read_text())['status']=='PASS_UNCONDITIONAL_GENERIC_FIRST_I_T_ZERO_PLANE_CLASSIFICATION'
'''
tail='''
rows=set(r for col in converted.values()for r in col);assert len(rows)==newinp['expected_residual_rows']==167
lit=json.loads(gzip.decompress((ROOT/newinp['literal_data']).read_bytes()));basis=lit['source_basis_keys'];assert len(basis)==73 and lit['target_keys']==[1665,1666,1667]
assert len(set(basis))==73 and all(key in converted and key<1665 for key in basis)
newDs=[]
for rec in lit['records']:
 den=fmpq_mpoly(rec['common_denominator'],uc);assert den and list(map(int,den.degrees()))==[12,0,0]
 nums=[fmpq_mpoly(q,uc)for q in rec['cleared_residual_source_numerators']];assert len(nums)==73
 acc={row:-den*converted[rec['target_key']].get(row,uZ)for row in rows}
 for key,mul in zip(basis,nums):
  for row,q in converted[key].items():acc[row]+=mul*q
 assert all(not q for q in acc.values()),'ORIGINAL_XY_ONE_ALLROW_IDENTITY_REJECTED'
 newDs.append(den);print('PASS_FRESH_ALL167_XY_ONE_QQ_ROWS',rec['target_key'],time.monotonic()-start,flush=True)
assert newDs[0]==newDs[1]==newDs[2]
bez=json.loads((ROOT/newinp['bezout_data']).read_text());decode=lambda ss:fmpq_poly([fmpq(c)for c in ss]);dd=decode(bez['D_coefficients']);rr=decode(bez['reciprocal_coefficients']);aa=decode(bez['A_coefficients']);bb=decode(bez['B_coefficients'])
assert dd.degree()==12 and dd[0] and rr==fmpq_poly(list(reversed(dd.coeffs()))) and aa*dd+bb*rr==1
assert newDs[0]==uc.from_dict({(j,0,0):c for j,c in enumerate(dd.coeffs())if c})
print('PASS_LITERAL_RECIPROCAL_BEZOUT_ALL_NONZERO_CLOSED_X',time.monotonic()-start,flush=True)
# Recheck reflection on the original full t=0 Pfaffian and three linear forms.
J=json.loads((ROOT/newinp['reflection_input']).read_text());jv=[sum((fmpq_mpoly(ss,src).compose(*sub)*v for ss,v in zip(row,V)),zero)for row in J['reflection_T']]
assert P.compose(*jv,y,x)==P
A=[[zero,zero,one*2],[-x/3,-one,-2*y/3],[one/2,zero,zero]]
for i in range(3):assert L[i].compose(*jv,y,x)==sum((A[i][j]*L[j]for j in range(3)),zero)
assert A[0][2]*(-A[1][1]*A[2][0])==one
print('PASS_ORIGINAL_P_AND_FULL_THREE_L_REFLECTION',time.monotonic()-start,flush=True)
# The old plane identities give an explicit finite remaining locus after reflection.
oldlit=json.loads(gzip.decompress((ROOT/inp['literal_data']).read_bytes()));H=fmpq_mpoly(newinp['plane_factor_H'],pc);xx,yy=pc.gens();base=xx**3*yy**3*(xx*yy-1)*H
assert list(map(int,H.degrees()))==[48,44] and len(H)==561
for rec in oldlit['records']:
 d=fmpq_mpoly(rec['common_denominator'],pc);assert d*base.leading_coefficient()==base*d.leading_coefficient()
assert H.gcd(H.compose(yy,xx)).is_constant()
report={'status':'PASS_ALL_CLOSED_XY_ONE_THREE_LINEAR_NECESSITY_AND_FINITE_PLANE_EXCEPTIONS','scope':newinp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_QQ_sources_rebuilt':826,'exact_constant_pivots':482,'residual_basis':73,'literal_targets':3,'all_rows_per_target':167,'curve_denominator_degree':12,'reciprocal_Bezout_literal_verified':True,'P_and_full_L_reflection_verified':True,'plane_H_bidegree':[48,44],'plane_H_terms':561,'H_and_reflection_coprime':True,'finite_remaining_set':'H(x,y)=H(y,x)=0, xy(xy-1)!=0','allclosed_plane_AS_sufficiency_or_exhaustion_proved':False,'full_AS4_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
# The copied source body uses src for its polynomial context; no executable parent tail is invoked.
Path('code/verify_'+SLUG+'.py').write_text(head+body+'\n# y=1/x; all removed factors are units on this curve.\n'+conv+tail)
print(SLUG)
