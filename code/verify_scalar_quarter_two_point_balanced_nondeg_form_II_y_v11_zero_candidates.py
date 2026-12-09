"""Complete nonzero-u11 original candidate chart, by exact polynomial identities."""
import gzip
import itertools
import hashlib
import json
import sys
import time
from pathlib import Path

import sympy as s
from flint import fmpq
from sympy.polys.matrices import DomainMatrix as DM

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates'
start = time.monotonic()
ip = ROOT / 'research_inputs' / (SLUG + '.json.gz')
zero_literal=json.loads(gzip.decompress(ip.read_bytes()))
full_path=ROOT/zero_literal['full_necessity_input']
assert hashlib.sha256(full_path.read_bytes()).hexdigest()==zero_literal['full_necessity_input_sha256']
literal=json.loads(gzip.decompress(full_path.read_bytes()))
dep = ROOT / literal['uniform_kernel_dependency']
assert hashlib.sha256(dep.read_bytes()).hexdigest() == literal['uniform_kernel_dependency_sha256']
z = s.Symbol('z', real=True)
x, y, u, w = s.symbols('x y u w', real=True)
params = [x, y, u, w]
chart = next(c for c in json.loads(dep.read_text())['charts'] if c['chart'] == 'v_one')
old = s.Matrix([[s.sympify(c, locals={str(p): p for p in params}).subs(
    {x: 0, y: z, u: 1, w: 0}) for c in row] for row in chart['polynomial_kernel']])
assert old[chart['compact_free_rows'], :] == s.eye(12)
a, b, c, d = Y
fresh = reconstruct_unit_kernel(
    [a*b, a*d, b*d-a*a, c*d, d*d-a*c, b*b+b*c+z*a*c], (z,), ())
assert fresh['uniform_constraint_rank'] == 54
assert fresh['kernel'].cols == 12
assert (fresh['kernel'] * old[fresh['free_rows'], :] - old).applyfunc(s.expand) == s.zeros(66, 12)

basis = literal['basis']
parse = lambda rows: s.Matrix([[s.sympify(c, locals={'z': z}) for c in row] for row in rows])
N = parse(basis['polynomial_kernel'])
T = parse(basis['old_to_reduced_top_basis'])
assert N.shape == (66, 12) and T.shape == (12, 12)
assert all(s.Poly(c, z, domain=s.QQ).degree() <= 1 for c in N)
assert all(s.denom(s.cancel(c)) == 1 or not s.denom(s.cancel(c)).has(z) for c in T)
field = s.QQ.frac_field(z)
assert (DM.from_Matrix(old).convert_to(field)*DM.from_Matrix(T).convert_to(field)
        - DM.from_Matrix(N).convert_to(field)).is_zero_matrix
assert DM.from_Matrix(T).convert_to(field).det() == field.one
assert T[11, :] == s.eye(12)[11, :]
# The exact extra determinant-one column operation used for the sparse identities.
N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
T[:,10]=T[:,10]+s.Rational(3,4)*T[:,4]+T[:,8]
assert (DM.from_Matrix(old).convert_to(field)*DM.from_Matrix(T).convert_to(field)-DM.from_Matrix(N).convert_to(field)).is_zero_matrix
assert DM.from_Matrix(T).convert_to(field).det()==field.one
assert T[11,:]==s.eye(12)[11,:]


native = native_pfaffians(N, (z,), ())
assert native['unit_denominator_exponents'] == [0]
ctx = native['context']
g = ctx.gens()
P = native['SS']
assert P
descriptors = literal['source_descriptors']
assert len(descriptors) == 5940
assert len(literal['identities'])==46
counts=[]
targets=[ctx.from_dict({tuple(mon):fmpq(co)for mon,co in terms})for terms in literal['quadrics']];assert len(targets)==46
for target,identity in zip(targets,literal['identities']):
 answer=ctx.constant(0);seen=set()
 for index,co in identity:
  assert isinstance(index,int)and 0<=index<len(descriptors)and index not in seen
  seen.add(index);indices,j,power=descriptors[index]
  assert len(indices)==8 and indices==sorted(set(indices))and all(isinstance(i,int)and 0<=i<12 for i in indices)
  assert isinstance(j,int)and 0<=j<12 and isinstance(power,int)and 0<=power<=2
  coefficient=fmpq(co);assert coefficient
  answer+=coefficient*native['pfaffian'](tuple(indices))*g[j]*g[-1]**power
 assert answer==P*target
 counts.append(len(seen));print('PASS_ORIGINAL_ALL_PARAMETER_QQ_Y_NECESSITY',str(target),len(seen),flush=True)


from flint import fmpq_mpoly_ctx,fmpq_mpoly
variables=s.symbols('v:12',real=True)+(z,);localvars={str(x):x for x in variables}
extctx=fmpq_mpoly_ctx.get(tuple(map(str,variables))+('h',),ordering='lex');eh=extctx.gens()[-1]
def embed(p):return extctx.from_dict({tuple(mon)+(0,):co for mon,co in p.to_dict().items()})
# q41 is a square, so over a field and z!=0 it proves v7=0 before the next restriction.
assert targets[41].subs({'v11':0})==g[7]**2*g[-1]**2
constants={'v11':0,'v7':0}
sources=[embed(q.subs(constants))for q in targets]+[embed(native['pfaffian'](tuple(range(6))+pair).subs(constants))for pair in itertools.combinations(range(6,12),2)]+[eh*embed(g[-1]*P.subs(constants))-1,extctx.constant(0)]
assert len(sources)==zero_literal['zero_chart_source_count']==63
normal=[s.sympify(co,locals=localvars)for co in zero_literal['zero_chart_targets']];answers=[extctx.constant(0)for unused in normal];seen=set()
for j,i,co in zero_literal['zero_chart_target_terms']:
 assert 0<=j<10 and 0<=i<63 and (j,i)not in seen;seen.add((j,i));answers[j]+=fmpq_mpoly(co,extctx)*sources[i]
assert all(answer==fmpq_mpoly(str(target.subs(variables[7],0)).replace('**','^'),extctx)for answer,target in zip(answers,normal))
print('PASS_ALL_TEN_ORIGINAL_ZERO_CHART_TARGET_LIFTS',len(seen),flush=True)

# Unique linear reduction and the two remaining polynomial consequences.
p,q,t=s.symbols('p q t',real=True);ell=p*z-q
sol={variables[0]:0,variables[1]:2*ell,variables[2]:p,variables[3]:-p/z,variables[4]:q/2,variables[5]:-3*p,variables[6]:p,variables[7]:0,variables[8]:q,variables[9]:ell*z/2,variables[10]:t,variables[11]:0}
assert all(s.cancel(normal[i].subs(sol))==0 for i in range(8))
assert s.cancel(normal[8].subs(sol)-(p*p+z*ell*ell))==0
assert s.cancel(normal[9].subs(sol)+2*ell*(t*t-z**3*ell*ell+2*p*z*ell))==0
# The l=0 branch forces p=q=0. The remaining P is -t³ and T col10 is A_z.
assert P.subs({str(v):0 for v in variables[:12]if str(v)!='v10'})==-g[10]**3
assert T[:,10]==s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,z,1,0,1,0])
print('PASS_ZERO_CHART_LINEAR_RECOVERY_AND_OLD_AS_COMPONENT',flush=True)

# The l!=0 branch normalizes l=1 and is exhausted by the following curve.
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from scalar_quarter_fixed_projection_kernel import PAIRS,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from apolar_native_quadratic_filtration import Matrix
from exact_multivariate_hilbert import quotient,hilbert
r=s.Symbol('r',real=True);B=GaussianMultivariateFunctionField(r);F=NativeQuadraticFunctionField(B,B.from_sympy(r**3*(16-r**3)))
def val(co):return F(B.from_sympy(co))
v=[F.zero]*12;v[0]=F.zero;v[1]=F(2);v[2]=val(r/2);v[3]=val(2/r);v[4]=val(-r**3/16-s.Rational(1,2));v[5]=val(-3*r/2);v[6]=val(r/2);v[7]=F.zero;v[8]=val(-r**3/8-1);v[9]=val(-r*r/8);v[10]=F.generator/8;v[11]=F.zero
curve_N=N.subs(z,-r*r/4)
CC=[[F.zero]*12 for unused in range(12)]
for row,(j,k)in enumerate(PAIRS):CC[j][k]=sum((val(curve_N[row,a])*v[a]for a in range(12)),F.zero);CC[k][j]=-CC[j][k]
from functools import lru_cache
@lru_cache(None)
def pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P
curve_K=s.QQ_I.frac_field(r);print('ACTUAL_ZERO_CHART_P',s.factor(curve_K.to_sympy(B.to_fraction_field(curve_K,P.a))),s.factor(curve_K.to_sympy(B.to_fraction_field(curve_K,P.b))),flush=True)
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j)),('NONZERO_ORIGINAL_PF',i,j)
def mat(rows,ncols):return Matrix(rows,ncols,F)
def inverse(M):
 n=M.rows;L=[list(row)for row in M.data];R=[[F(int(i==j))for j in range(n)]for i in range(n)]
 for c in range(n):
  j=next(j for j in range(c,n)if L[j][c]);L[c],L[j]=L[j],L[c];R[c],R[j]=R[j],R[c];p=L[c][c];L[c]=[a/p for a in L[c]];R[c]=[a/p for a in R[c]]
  for j in range(n):
   if j!=c:
    p=L[j][c]
    if p:L[j]=[a-p*b for a,b in zip(L[j],L[c])];R[j]=[a-p*b for a,b in zip(R[j],R[c])]
 out=mat(R,n);assert(M*out).equals(mat([[F(int(i==j))for j in range(n)]for i in range(n)],n));return out
A=mat([row[:6]for row in CC[:6]],6);graph=mat([row[:6]for row in CC],6)*inverse(A);C=mat(CC,12);assert(graph*A*graph.transpose()).equals(C)
a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c-r*r*a*c/4]],*[s.I*q for q in WEDGES]);frame=mat([[val(co)for co in row]for row in frame0.tolist()],12);R=frame*graph;WW=frame*C*frame.transpose();W=[co for row in WW.data for co in row];assert all(W[RIGHT[j]]+val(s.I)*W[j]==F.zero for j in range(256));print('ACTUAL_ZERO_CHART_ALL15PF_RANK6_256CYCLIC_PASS',time.monotonic()-start,flush=True)

assert P.a==B.from_sympy((r**3-8)*r**3*(r**3-24)/256)
assert P.b==B.from_sympy((r**3-8)*(r**3+8)/256)
assert P.norm()==B.from_sympy(r**3*(r**3-8)**5/32768)
D=s.Poly(r*(r**3-8),r,domain=s.QQ_I)
for row in R.data:
 for co in row:
  for component in [co.a,co.b]:
   denominator=s.Poly(B.to_fraction_field(curve_K,component).denom.as_expr(),r,domain=s.QQ_I)
   while denominator.degree()>0:
    common=denominator.gcd(D);assert common.degree()>0;denominator=denominator.exquo(common)
# Exact full projection-normalizer covariance for any AS members of this curve.
weights=[2,1,0,0,2,1,2,2,1,1,0,0];characters=[0,2,1,0,2,1,1,0,2,0,2,1]
for row,(i,j)in enumerate(PAIRS):
 for k in range(12):
  if N[row,k]:
   for (power,),coefficient in s.Poly(N[row,k],z,domain=s.QQ).terms():assert (characters[k]-2*power-weights[i]-weights[j])%3==0
zeta=s.Symbol('zeta')
for k,co in enumerate(v):
 for component in [co.a,co.b]:
  expression=curve_K.to_sympy(B.to_fraction_field(curve_K,component));num,den=s.together(expression.subs(r,zeta*zeta*r)-zeta**((characters[k]-2)%3)*expression).as_numer_denom()
  assert s.rem(s.Poly(num,zeta),s.Poly(zeta**3-1,zeta)).is_zero
# Thus all candidate identities and the relation basis extend to every r(r³-8)!=0
# on the curve, including the ramified h=0 fibers. AS regularity does not follow.
print('PASS_ALL_CLOSED_ORIGINAL_ZERO_CHART_CURVE_CANDIDATES',flush=True)
# Generic actual dual, with original relations and no apolar substitution.
data={k:{j:R.data[j][k]for j in range(16)if R.data[j][k]}for k in range(6)};co,free,piv=quotient(data,16,F);assert len(free)==10
dual=[[(i,j,co[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if co[4*i+j].get(k)]for k in range(10)]
HD,steps=hilbert(dual,F,5);assert HD==[1,4,6,4,1,0]
flat3={j:{k:W[4*j+k]for k in range(4)if W[4*j+k]}for j in range(64)};unused,free3,piv3=quotient(flat3,4,F);assert not free3
print('PASS_GENERIC_ACTUAL_QUADRATIC_DUAL_FINITE_FROBENIUS_NOT_KOSZUL',flush=True)
report={
 'status':'PASS_COMPLETE_ZERO_U11_CANDIDATE_ATLAS_GENERIC_DUAL_NOT_AS',
 'scope':zero_literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'original_necessary_quadrics_replayed':46,'zero_chart_source_lift_targets':10,'nonzero_lift_terms':len(seen),
 'square_consequence':'q41|u11=0=z²*v7², hence v7=0 over fields when z!=0',
 'linear_reduction':'l=pz-q; original reduced v=(0,2l,p,-p/z,q/2,-3p,p,0,q,lz/2,t,0)',
 'remaining_conditions':['p²+z*l²=0','l*(t²-z³*l²+2pz*l)=0'],
 'l_zero_component':'P=-t³, normalize t=1 to the proved A_z',
 'l_nonzero_component':'normalize l=1, z=-r²/4 and h=8t; h²=r³(16-r³), r(r³-8)!=0',
 'curve_original_P':'(r³-8)*(r³*(r³-24)+h*(r³+8))/256',
 'curve_original_P_norm':'r³*(r³-8)^5/32768',
 'all_closed_candidate_identity_scope':'Original15Pf/rank6/cyclic256 and regular six-relation basis, including ramified h=0. No AS conclusion.',
 'generic_actual_dual_H':HD,'generic_dual_Frobenius':'Original actual dual matches original apolar14641 by exact rank4/6/4 and H through5 zero; generic field only.',
 'conditional_AS_member_isomorphisms':'rprime³=r³ and hprime=h; Aut_gr=Gm. Distinct from the old A and u11-nonzero B AS families.',
 'CAS_required_for_replay':False,'finite_field_required_for_replay':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['This verifier proves candidates and a generic finite dual only; the dependent y_line_complete verifier and written rank-specialization proof exclude the curve from the target AS4 class.','Other correction directions/configurations and global classification remain open.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_COMPLETE_ZERO_U11_CANDIDATE_ATLAS_NOT_AS',time.monotonic()-start,flush=True)
