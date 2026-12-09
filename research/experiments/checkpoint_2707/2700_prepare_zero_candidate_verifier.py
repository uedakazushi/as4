from pathlib import Path
import json,gzip,hashlib
base_slug='scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_nonzero_complete';slug='scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates';base_path='research_inputs/'+base_slug+'.json.gz';lift=json.loads(Path('work/2697_zero_chart_target_lifts.json').read_text());assert lift['source_count']==63
data={'full_necessity_input':base_path,'full_necessity_input_sha256':hashlib.sha256(Path(base_path).read_bytes()).hexdigest(),'zero_chart_source_count':63,'zero_chart_target_terms':lift['terms'],'zero_chart_targets':['v0','v7','v5+3*v6','2*v4-v8','v2-v6','2*v6*z-v1-2*v8','v3*z+v6','v1*z-4*v9','v6**2+v1*v9','16*v3*v9**2+16*v9**3-v1*v10**2'],'scope':'Complete original P-unit rank6 u11=0 candidate atlas at z!=0: old A_z or a quadratic curve E_(r,h), h²=r³(16-r³), r(r³-8)!=0. AS/Koszulity of E is NOT claimed; its geometric-generic actual dual is finite Frobenius.'}
Path('research_inputs/'+slug+'.json.gz').write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),9,mtime=0))
src=Path('code/verify_'+base_slug+'.py').read_text();src=src[:src.index('# A separate original boundary identity')];src=src.replace(base_slug,slug)
old="literal = json.loads(gzip.decompress(ip.read_bytes()))";new="zero_literal=json.loads(gzip.decompress(ip.read_bytes()))\nfull_path=ROOT/zero_literal['full_necessity_input']\nassert hashlib.sha256(full_path.read_bytes()).hexdigest()==zero_literal['full_necessity_input_sha256']\nliteral=json.loads(gzip.decompress(full_path.read_bytes()))";assert old in src;src=src.replace(old,new)
extra='''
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
'''
# Reuse only the explicit exact original-field reconstruction, not a work/ runtime import.
curve=Path('work/2695_zero_v11_quadratic_candidate_growth.py').read_text();a=curve.index("r=s.Symbol('r',real=True)");b=curve.index('primal=')
curve=curve[a:b]
curve=curve.replace("r=s.Symbol('r',real=True);z=s.Symbol('z',real=True);", "r=s.Symbol('r',real=True);")
a=curve.index("literal=json.loads");b=curve.index('CC=[[',a)
curve=curve[:a]+"curve_N=N.subs(z,-r*r/4)\n"+curve[b:]
curve=curve.replace('val(N[row,a])','val(curve_N[row,a])')
# Avoid overwriting original coordinate matrix T used below; the field graph gets a distinct name.
curve=curve.replace('T=mat([row[:6]for row in CC],6)*inverse(A);','graph=mat([row[:6]for row in CC],6)*inverse(A);').replace('(T*A*T.transpose())','(graph*A*graph.transpose())').replace('R=frame*T;','R=frame*graph;')
# P now denotes the new curve's actual Pfaffian; use a distinct rational field name.
curve=curve.replace('K=s.QQ_I.frac_field(r);','curve_K=s.QQ_I.frac_field(r);').replace('K.to_sympy(B.to_fraction_field(K,','curve_K.to_sympy(B.to_fraction_field(curve_K,')
imports='''from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from scalar_quarter_fixed_projection_kernel import PAIRS,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from apolar_native_quadratic_filtration import Matrix
from exact_multivariate_hilbert import quotient,hilbert
'''
tail='''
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
 'CAS_required_for_replay':False,'finite_field_required_for_replay':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Koszulity and all closed AS status of the quadratic-curve family remain unproved.','Other correction directions/configurations and global classification remain open.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n')
print('PASS_COMPLETE_ZERO_U11_CANDIDATE_ATLAS_NOT_AS',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(src+extra+imports+curve+tail)
