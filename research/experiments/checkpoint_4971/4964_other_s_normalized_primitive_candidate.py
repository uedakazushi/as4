from pathlib import Path
import json,sys,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();rec=json.load(open('work/4947_other_s_conic_rationalization_verified.json'));zs=S.Symbol('z');B=GaussianMultivariateFunctionField(zs);F=IteratedQuadraticAlgebra(B,2)
def decode(v,K):
 if isinstance(K,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(K,fmpq_mpoly(v['real'],K.context),fmpq_mpoly(v['imag'],K.context),fmpq_mpoly(v['den'],K.context))
 return NativeQuadraticFraction(K,decode(v[0],K.base),decode(v[1],K.base))
W=[decode(v,F)for v in rec['W']];R=[[decode(v,F)for v in row]for row in rec['R']];u=decode(rec['u_of_z'],F);one=F.one;z=F(B(zs));r=F.generator;H=[{1:one,4:one},{3:one,12:one},{7:u,13:u},{11:u,14:u},{15:one},{5:u}]
for k,(i,j)in enumerate(itertools.combinations(range(4),2)):
 co=one/(2*F(S.I))*(u if k>=3 else one);H.append({4*i+j:co,4*j+i:-co})
C=[[sum((ca*W[16*a+b]*cb for a,ca in H[i].items()for b,cb in H[j].items()),F.zero)for j in range(12)]for i in range(12)];assert all(C[i][j]==-C[j][i]for i in range(12)for j in range(12))
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert full_norm(P)
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pairs=list(itertools.combinations(range(12),2));V=[C[pairs[j][0]][pairs[j][1]]for j in family['compact_free_rows']]
assert all(not leaf.imag for v in V+[P]for leaf in[v.a,v.b]);rr=S.sqrt(2);A=S.QQ.algebraic_field(rr);L=A.frac_field(zs);FF=L.field
def cv(v):return L.from_sympy(B.to_sympy(v.a)+rr*B.to_sympy(v.b))
vs=[cv(v)for v in V];den=vs[0].denom.ring.one
for v in vs:den=den*(v.denom//den.gcd(v.denom))
nums=[v.numer*(den//v.denom)for v in vs];g=nums[0]
for v in nums[1:]:g=g.gcd(v)
assert g;nums=[p//g for p in nums];normalizer=nums[4].LC;nums=[p/normalizer for p in nums];scale=FF.new(den,g)/normalizer;pp=scale**3*cv(P);pn,pd=pp.numer,pp.denom;pn=pn/pn.LC;pd=pd/pd.LC;numexpr,denexpr=pn.as_expr(),pd.as_expr();fn=S.factor(numexpr,extension=rr);fd=S.factor(denexpr,extension=rr);print('PRIMITIVE_COMPACT_COORDINATE_DEGREES',[p.degree()for p in nums],flush=True);print('PRIMITIVE_P_NUMERATOR_FACTORED',fn,flush=True);print('PRIMITIVE_P_DENOMINATOR_FACTORED',fd,flush=True)
report={'status':'PASS_EXACT_OTHER_S_PRIMITIVE_PROJECTIVE_COMPACT_CANDIDATE_GEOMETRY','all15_original_border_Pf_zero_after_exact_frame_left_inverse':True,'compact_coordinate_degrees':[str(p.degree())for p in nums],'primitive_compact_polynomials':[str(p.as_expr())for p in nums],'scale':str(L.to_sympy(scale)),'primitive_P_monic_numerator':str(numexpr),'primitive_P_monic_denominator':str(denexpr),'primitive_P_num_factored':str(fn),'primitive_P_den_factored':str(fd),'seconds':time.monotonic()-st,'closed_AS_completeness_proved':False};Path('work/4964_other_s_normalized_primitive_candidate_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
