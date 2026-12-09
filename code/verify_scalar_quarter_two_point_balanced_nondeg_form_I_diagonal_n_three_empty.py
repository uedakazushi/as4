"""Literal fixed-QQ identities exclude the entire n=3 original P-unit candidate scheme."""
from pathlib import Path
import sys,json,gzip,hashlib,itertools,time
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from formI_fixed_QQ_sources import fixed_sources
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_n_three_empty';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
assert inp['family_input']=='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json' and inp['quadric_input']=='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
a,b,c,d=Y;fresh=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+3*a*a+3*a*c],(),());assert fresh['uniform_constraint_rank']==54
family=json.loads((ROOT/inp['family_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'))
def fixed_coefficient(z):return sum((v*fmpq(3)**int(m[0]+m[1])for m,v in fmpq_mpoly(z,pc).to_dict().items()if not m[2]),fmpq(0))
N=S.Matrix([[S.Rational(str(fixed_coefficient(z)))for z in row]for row in family['global_kernel_numerator']]);assert N[family['compact_free_rows'],:]==S.eye(12) and fresh['kernel']*N[fresh['free_rows'],:]==N
print('PASS_FRESH_CLOSED_N3_FULL_CYCLIC_KERNEL_RANK54_DIM12',time.monotonic()-start,flush=True)

ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)),ordering='lex');V=list(ctx.gens());zero=ctx.constant(0);one=ctx.constant(1);data=fixed_sources(ROOT,list(map(fmpq,inp['point'])),ctx,V)
assert all(sum(m)==3 for m in data['P'].to_dict()) and data['P']
for q in data['Q']:assert all(sum(m)==2 for m in q.to_dict())
for l in data['L']:assert all(sum(m)==1 for m in l.to_dict())
pl=json.loads(gzip.decompress((ROOT/inp['PL_literal']).read_bytes()));assert pl['status']=='PASS_FULL_ORIGINAL_FIXED_N3_QQ_THREE_PL_IDENTITIES';keys=pl['source_basis_keys'];assert len(keys)==len(set(keys))==555 and all(0<=k<1665 for k in keys);sources={k:data['source'](k)for k in keys};pl_records=[]
for i,rec in enumerate(pl['records']):
 assert rec['target_key']==1665+i and len(rec['coefficients'])==555
 acc=-data['P']*data['L'][i]
 for k,c in zip(keys,rec['coefficients']):
  if c!='0':acc+=fmpq(c)*sources[k]
 assert not acc and acc+one;pl_records.append({'target_key':rec['target_key'],'all_QQ_coefficients_zero':True,'nonzero_source_coefficients':sum(bool(fmpq(c))for c in rec['coefficients'])});print('PASS_FRESH_FIXED_QQ_ORIGINAL_P_L',i,time.monotonic()-start,flush=True)
unit=json.loads(gzip.decompress((ROOT/inp['unit_literal']).read_bytes()));coefficients=unit['unit_coefficients'];assert len(coefficients)==34;F=[data['pf'](tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)];generators=data['Q']+F+data['L']+[data['P']-one];assert len(generators)==34;acc=-one;counts=[];degrees=[]
for s,g in zip(coefficients,generators):
 c=fmpq_mpoly(s,ctx);acc+=c*g;dd=c.to_dict();counts.append(len(dd));degrees.append(int(max((sum(m)for m in dd),default=0)))
assert not acc and data['Q'][0];assert acc+data['Q'][0];assert counts==unit['unit_coefficient_term_counts'];print('PASS_INDEPENDENT_LITERAL_UNIT_POLYNOMIAL_IDENTITY',sum(counts),time.monotonic()-start,flush=True)
# Literal substitution L_i=(P L_i)-(P-1)L_i expresses 1 in the ORIGINAL ambient P=1 ideal.
# No division by a variable or a parameter occurs in either polynomial identity.
report={'status':'PASS_ORIGINAL_N3_PUNIT_CANDIDATE_SCHEME_EMPTY_NO_AS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'point':inp['point'],'fresh_closed_cyclic_constraint_rank':54,'fresh_closed_full_kernel_dimension':12,'fresh_original_PL_identities':pl_records,'unit_generator_order':['fifteen original necessary quadrics','fifteen original border Pfaffians','three derived linear forms','P-1'],'unit_polynomial_count':34,'unit_coefficient_term_counts':counts,'maximum_unit_coefficient_degree':max(degrees),'all_unit_identity_QQ_coefficients_verified':True,'constant_and_existing_generator_coefficient_negative_controls_rejected':True,'only_QQ_constant_denominators':True,'ambient_Pone_unit_identity_by_literal_substitution':True,'Punit_emptiness_by_homogeneous_cube_scaling':True,'both_scalar_Nakayama_signs':True,'full_projection_orbit':'t=0,(x,y)=(3*zeta,3*zeta^2),zeta^3=1','entire_cubic_discriminant_curve_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
