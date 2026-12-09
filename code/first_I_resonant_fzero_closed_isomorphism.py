"""Actual all-parameter tensor actions on the primitive resonant fixed family."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from exact_iterated_quadratic_algebra import full_norm
from first_I_tzero_resonant_quartic import build_candidate,original_tensors

def verify_closed_isomorphism(root):
 st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(B,2);h=K(B(hs));r=K.generator;u=h**3
 def make(H,R):
  model=build_candidate(root,K,H,R);scale=(64+44*R)*H**6+4*H**3+20*R-28;V=[scale*v for v in model['V']];tensors=original_tensors(model,K);return model,V,[[scale*v for v in q['tensor']]for q in tensors]
 source,U,wt=make(h,r);target,V,zt=make(1/h,-r);same,opposite,_=make(h,-r);x,y=source['x'],source['y'];assert target['x']==y and target['y']==x;assert U[4]==4*u and -(U[3]-y*U[4]-2*U[6])/(2*U[4])==h
 data=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'))
 @functools.cache
 def parameter(text):return sum((K(int(c.numerator))/int(c.denominator)*x**int(a)*y**int(b)for(a,b,t),c in fmpq_mpoly(text,pc).to_dict().items()if not t),K.zero)
 raw=[sum((parameter(c)*v for c,v in zip(row,U)if c!='0'),K.zero)for row in data['reflection_T']];assert raw==[h**7*v for v in V]
 perm=[3,2,1,0];gw=[0,5,2,1]
 for sign,(w,z)in enumerate(zip(wt,zt)):
  for a,b,c,d in itertools.product(range(4),repeat=4):
   j=64*a+16*b+4*c+d;k=64*perm[a]+16*perm[b]+4*perm[c]+perm[d];assert w[k]==h**7*z[j]
   parity=(-1)**sum(i in [1,3]for i in [a,b,c,d]);assert parity*w[j]==-w[j]
   weight=sum(gw[i]for i in [a,b,c,d])-3
   for leaf in [w[j].a,w[j].b]:
    if not leaf:continue
    dw={4*int(e[0])%6 for e in leaf.den.monoms()};nw={4*int(e[0])%6 for pol in [leaf.real,leaf.imag]for e in pol.monoms()};assert len(dw)==len(nw)==1 and(next(iter(nw))-next(iter(dw))-weight)%6==0
 family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[i][0]]+fw[pairs[i][1]])%6 for i in family['compact_free_rows']]
 for j,v in enumerate(U):
  for leaf in [v.a,v.b]:
   if not leaf:continue
   assert leaf.den.total_degree()==0
   assert all((4*int(e[0])-vc[j]+vc[11])%6==0 for pol in [leaf.real,leaf.imag]for e in pol.monoms())
 assert x-same['x']==4*r*(u-1)/h and y-same['y']==4*r*(u-1)/h**2
 difference=U[11]-opposite[11];assert difference==r*(88*h**6+40) and difference-128*r==88*r*(u-1)*(u+1);assert U[4]==opposite[4]==4*u
 q=S.Symbol('q');assert S.gcd(q**6-1,q**4-1)==q*q-1;assert full_norm(128*r)
 return {'status':'PASS_ALL_CLOSED_PRIMITIVE_FIXED_FAMILY_COMPLETE_NORMALIZER_ACTION_AND_DISJOINT_COMPONENTS','H_recovery_from_U4_unit_all_h_nonzero':True,'actual_J_all12_coordinate_identity':'T_J*U_r(h)=h^7*U_{-r}(1/h)','actual_J_both256_tensor_identities_verified':True,'actual_diagonal_both256_tensor_weight_identities_verified':True,'diagonal_generator_action':'D(q),q^6=1: h->q^4*h,r fixed; W(hnew)=q^(-3)*D(q)^tensor4 W(h)','primitive_all12_diagonal_coordinate_weights_verified':True,'g_tensor_eigenvalue_at_every_family_point':-1,'opposite_r_families_disjoint_at_all_closed_parameters_proof_identities_verified':True,'coefficient_difference_same_marked_h':['4*r*(h^3-1)/h','4*r*(h^3-1)/h^2'],'U11_difference_when_h3_equals1':'128*r != 0','unreflected_point_stabilizer_polynomial_gcd':'gcd(q^6-1,q^4-1)=q^2-1','full_family_classification_requires_written_intrinsic_projection_normalizer_argument':True,'seconds':time.monotonic()-st}
