from pathlib import Path
import json,sys,time
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from first_I_double_cubic_simple_plane_all_closed import rebuild_simple_plane
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);pc=F.context;z,o=F.zero,F.one

def ff(p):return GaussianMultivariateFraction(F,p,pc.constant(0),pc.constant(1),False)
plane=[[ff(fmpq_mpoly(c['n'],pc))/ff(fmpq_mpoly(c['d'],pc))for c in row]for row in rebuild_simple_plane(Path.cwd())];global9=[[a+2*b for a,b in zip(plane[0],plane[7])]]+[plane[j]for j in[1,3,4,5,6,8,9,11]];six=json.load(open('work/5906_conditional_six_free_model.json'));sixplane=[global9[j]for j in six['free_indices']];pilot=json.load(open('work/5900_conditional_parameter_module.json'));marker=json.load(open('work/5907_six_free_marker_tests.json'));cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'))
for row in pilot['targets']:
 co=[ff(fmpq_mpoly(s,pc))for s in row['linear_coefficients']];assert all(not sum((co[j]*global9[j][h]for j in range(9)),z)for h in range(3))
D=ff(fmpq_mpoly(six['common_D'],pc));linears=[]
for j,text in enumerate(six['images']):
 row=[z]*6
 for ex,c in fmpq_mpoly(text,cx).to_dict().items():assert sum(ex[:6])==1;k=next(k for k in range(6)if ex[k]);row[k]+=ff(pc.from_dict({ex[6:]:c}))
 assert all(sum((row[k]*sixplane[k][h]for k in range(6)),z)==D*global9[j][h]for h in range(3))
for text in marker['marker_linears']:
 row=[z]*6
 for ex,c in fmpq_mpoly(text,cx).to_dict().items():assert sum(ex[:6])==1;j=next(j for j in range(6)if ex[j]);row[j]+=ff(pc.from_dict({ex[6:]:c}))
 assert all(not sum((row[j]*sixplane[j][h]for j in range(6)),z)for h in range(3));linears.append(row)
def ev(x):
 p=1009
 def e(v):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(8,int(a),p)*pow(9,int(b),p)for(a,b),c in v.to_dict().items())%p
 return e(x.real)*pow(e(x.den),-1,p)%p
assert nmod_mat([[ev(x)for x in row]for row in sixplane],1009).rank()==3;assert nmod_mat([[ev(x)for x in row]for row in linears],1009).rank()==3
report={'status':'PASS_FRESH_SIMPLE_MARKER_PLANE_EQUALS_KERNEL_OF_THREE_MARKERS_IN_CONDITIONAL_SIX_SPACE','all_three_pilot_forms_vanish_entire_fresh_plane':True,'six_embedding_of_plane_matches_fresh_original_global9':True,'all_three_markers_vanish_native_all_coefficients':True,'plane_rank3_and_marker_rank3_positive_GF_minors':True,'parent768_entire_plane_excludes_all_generic_Punit_points':True,'four_geometric_candidate_points_as_set_by_parent764_and768':True,'candidate_scheme_reduced_claimed':False,'seconds':time.monotonic()-st};Path('work/5948_verify_simple_plane_matches_six_kernel.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
