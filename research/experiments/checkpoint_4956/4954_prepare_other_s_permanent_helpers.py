from pathlib import Path
import json
source=Path('work/4938_resonant_other_s_u_finite_Koszul.py').read_text();body=source[source.index('st=time.monotonic();'):source.index('errors=[]')];body=body.replace('verify_full_models(Path.cwd())','verify_full_models(root)').replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())")
# After exact h-to-u descent the old F is the eta quadratic algebra over KU.
conic='''oldF=F;oldKU=KU;oldBU=BU;u=KU(BU(us));rr=KU.generator;CC=(835-592*rr)/2116;kappa=(40*rr-57)/7;DD=u**3+(209-156*rr)/46*u**2+(-1614+1140*rr)/46*u+(-3281+2320*rr)/46
assert oldF.square==u*u*CC*(u-1)*(u-kappa)/(DD*DD)
zs=S.Symbol('z');BZ=GaussianMultivariateFunctionField(zs);KZ=IteratedQuadraticAlgebra(BZ,2);z=KZ(BZ(zs));rz=KZ.generator;CZ=(835-592*rz)/2116;kZ=(40*rz-57)/7;UZ=(z*z-CZ*kZ)/(z*z-CZ);DZ=UZ**3+(209-156*rz)/46*UZ**2+(-1614+1140*rz)/46*UZ+(-3281+2320*rz)/46;eta=UZ*(UZ-1)*z/DZ
@functools.cache
def polynomial(text):return sum((KZ(int(c.numerator))/int(c.denominator)*UZ**int(e[0])for e,c in fmpq_mpoly(text,BU.context).to_dict().items()),KZ.zero)
def eb(v):return(polynomial(str(v.real))+KZ(S.I)*polynomial(str(v.imag)))/polynomial(str(v.den))
def ek(v):return eb(v.a)+rz*eb(v.b)
def ef(v):return ek(v.a)+eta*ek(v.b)
assert eta*eta==ek(oldF.square)and eta*DZ/(UZ*(UZ-1))==z
WZ=[ef(v)for v in W];RZ=[[ef(v)for v in row]for row in R];c=(256*rz-192)/23;b=(3819-2700*rz)/2116;assert full_norm(c*b);QZ=IteratedQuadraticAlgebra(KZ,c*z*(z*z-b));assert QZ.square==decode(literals['auxiliary_square'],KZ);points=[[decode(v,QZ)for v in row]for row in literals['points']];assert len(points)==6 and all(len(row)==4 for row in points)
for current,nxt in [(0,0),(1,1),(2,3),(3,4),(4,5),(5,2)]:
 for column in range(6):assert not sum((QZ(RZ[4*i+j][column])*points[nxt][i]*points[current][j]for i in range(4)for j in range(4)),QZ.zero)
print('PASS_FRESH_ORIGINAL_OTHER_S_MODEL_U_DESCENT_CONIC_PULLBACK_AND_ALL_POINT_CYCLES',time.monotonic()-st,flush=True)
return {'B':BZ,'F':KZ,'Q':QZ,'W':WZ,'R':RZ,'points':points,'u':UZ,'eta':eta,'model_seconds':time.monotonic()-st}
'''
header='''"""Fresh original other-s candidate, invariant descent and rational conic model."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_full_candidates import verify_full_models
'''
Path('code/first_I_resonant_other_s_rational_model.py').write_text(header+'\ndef construct_rational_model(root,literals):\n'+''.join(' '+line+'\n'for line in(body+conic).splitlines()))
# The finite verifier receives the fresh original tensor, not cached tensor literals.
s=Path('work/4948_rationalized_other_s_finite_Koszul.py').read_text();a=s.index('def scalar(');b=s.index('embedding=None');evalpart=s[a:b];a=s.index('reference=json.load(');b=s.index('result=certify(',a);canonical=s[a:b].replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text())")
finish='''result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(reference['full']),unit_callback=unit,unit_pivot_search=True,coordinate_data=data);norms=result.pop('pivot_norms');assert len(norms)==189 and len(result['basis_trace'])==150 and all(full_norm(v)for v in norms)
det3=F.zero
for permutation in itertools.permutations(range(4)):
 sign=(-1)**sum(permutation[i]>permutation[j]for i in range(4)for j in range(i+1,4));term=F(sign)
 for i,j in enumerate(permutation):term*=B3[i][j]
 det3+=term
assert full_norm(det3)
polys={}
def put(poly):
 assert poly;polys[str(poly)]=poly
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(v.den)
 else:walk(v.a);walk(v.b)
def unitnorm(v):
 n=full_norm(v);assert n;walk(n);put(n.real*n.real+n.imag*n.imag)
for v in W+[v for row in R for v in row]+[v for row in points for v in row]+[uF,Q.square]:walk(v)
for degree in coordinates:
 for row in coordinates[degree]:
  for v in row:walk(v)
 for row in reps[degree]:
  for v in row.values():walk(v)
for v in [pa,det3,W[word],uF]+norms:unitnorm(v)
D=fmpq_poly([1])
for poly in polys.values():
 dd=poly.to_dict();degree=max(e[0]for e in dd);ff=fmpq_poly([dd.get((j,),0)for j in range(degree+1)])
 if ff.degree()==0:continue
 ff=ff/ff.leading_coefficient();sf=ff//ff.gcd(ff.derivative());D*=sf//D.gcd(sf)
assert D.degree()==221 and D.gcd(D.derivative()).degree()==0 and list(map(str,D.coeffs()))==literals['localization_D_coefficients']
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
return {'status':'PASS_FRESH_ORIGINAL_RATIONALIZED_OTHER_S_FINITE_KOSZUL_ON_EXPLICIT_D221_OPEN','fresh_original_model_seconds':model['model_seconds'],'sample_embedding':embedding,'separate_outer_rank_proofs':{'degree1_3_positive_minor_columns':cols,'degree2_alternating6_Pfaffian_full_norm':encode(full_norm(pa)),'degree3_4minor_full_norm':encode(full_norm(det3)),'degree4_nonzero_word':word,'degree4_top_full_norm':encode(full_norm(W[word]))},'finite_filtration':result,'inner_full_nonzero_norms':189,'full_inner_norms':[encode(full_norm(v))for v in norms],'all_source_coordinate_and_point_denominators_and_all_norm_numerators_supported':True,'localization_D_degree':D.degree(),'localization_D_coefficients':list(map(str,D.coeffs())),'canonical_apolar_coordinates_rank_independence_verified_separately':True,'auxiliary_curve_j':1728,'all_closed_D_nonzero_AS_uses_written_localization_proof':True,'seconds':time.monotonic()-st}
'''
setup='''st=time.monotonic();model=construct_rational_model(root,literals);B,F,Q,W,R,points,uF=[model[k]for k in ['B','F','Q','W','R','points','u']];embedding=literals['sample_embedding'];p,at,im,roots=embedding;assert S.isprime(p)and(im*im+1)%p==0 and roots[0]*roots[0]%p==2
'''
set2='''assert roots[1]*roots[1]%p==ev(Q.square,at,im,roots[:-1],p);sample=lambda v:ev(v,at,im,roots,p);assert len({tuple(sample(v)for v in row)for row in points})==6
'''
header2='''"""Finite original apolar proof with independent rank witnesses and exact open."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from first_I_resonant_other_s_rational_model import construct_rational_model
'''
Path('code/first_I_resonant_other_s_uniform_Koszul.py').write_text(header2+'\ndef verify_uniform_other_s(root,literals):\n'+''.join(' '+line+'\n'for line in(setup+evalpart+set2+canonical+finish).splitlines()))
r=json.load(open('work/4947_other_s_conic_rationalization_verified.json'));inv=json.load(open('work/4953_other_s_localization_inventory_verified.json'));data={'schema_version':1,'scope':'Explicit six filtration points over the rationalized other-s candidate curve and j1728 auxiliary curve; source tensors must be rebuilt fresh.','auxiliary_square':r['aux_square'],'points':r['points'],'sample_embedding':[1009,2,469,[439,421]],'localization_D_degree':221,'localization_D_coefficients':inv['D_coefficients']};Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul_literals.json').write_text(json.dumps(data,indent=2)+'\n')
print('PREPARED_TWO_NEW_HELPERS_AND_POINT_D221_LITERALS')
