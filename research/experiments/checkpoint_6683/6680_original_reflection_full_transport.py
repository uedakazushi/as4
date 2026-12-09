"""Global original reflection transport, before any L/flat-six assumptions."""
from pathlib import Path
import functools,hashlib,itertools,json,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
started=time.monotonic();family_path=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');reflection_path=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');family=json.load(open(family_path));reflection=json.load(open(reflection_path))
ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));gens=ctx.gens();V=gens[:12];x,y,t=gens[12:];zero=ctx.constant(0);one=ctx.constant(1)
J=[[fmpq_mpoly(s,ctx)for s in row]for row in reflection['reflection_T']];JV=[sum((c*v for c,v in zip(row,V)),zero)for row in J]
Jswap=[[c.compose(*(list(V)+[y,x,t]))for c in row]for row in J]
assert all(sum((Jswap[i][h]*J[h][j]for h in range(12)),zero)==(one if i==j else zero)for i in range(12)for j in range(12))
C=[[zero for _ in range(12)]for _ in range(12)]
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=sum((fmpq_mpoly(s,ctx)*v for s,v in zip(row,V)),zero);C[j][i]=-C[i][j]
Cn=[[c.compose(*(JV+[y,x,t]))for c in row]for row in C]
D=[[zero for _ in range(12)]for _ in range(12)]
for i,j,c in [(3,0,one),(1,1,one),(4,2,-one),(0,3,one),(2,4,-one),(5,5,one),(2,5,x),(4,5,y)]:D[i][j]=c
pairs=list(itertools.combinations(range(4),2));perm=[3,2,1,0]
for j,(a,b)in enumerate(pairs):
 q=(perm[a],perm[b]);sign=1 if q[0]<q[1]else-1;q=tuple(sorted(q));D[6+pairs.index(q)][6+j]=ctx.constant(sign)
DC=[[sum((D[i][h]*Cn[h][j]for h in range(12)if D[i][h]),zero)for j in range(12)]for i in range(12)]
transport=[[sum((DC[i][h]*D[j][h]for h in range(12)if D[j][h]),zero)for j in range(12)]for i in range(12)]
assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'
def determinant(M):
 if len(M)==1:return M[0][0]
 return sum(((-1)**j*M[0][j]*determinant([row[:j]+row[j+1:]for row in M[1:]])for j in range(len(M))if M[0][j]),zero)
assert determinant([row[:6]for row in D[:6]])==one
for i in range(6):assert all(not D[i][j]for j in range(6,12))
assert determinant([row[6:]for row in D[6:]])==one
# Independently bind D to the actual generator permutation on all frame entries.
import sympy as S
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
a,b,c,d=Y;sx,sy,st=S.symbols('x y t',real=True)
Q=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+sx*a*a+sy*a*c+st*b*c]
F=S.Matrix.hstack(*[tensor_quad(q)for q in Q],*[S.I*q for q in WEDGES]);P4=S.zeros(4)
for j,i in enumerate(perm):P4[i,j]=1
Ds=S.Matrix([[S.sympify(str(c).replace('^','**'),locals={'x':sx,'y':sy,'t':st})for c in row]for row in D])
assert(S.kronecker_product(P4,P4)*F.xreplace({sx:sy,sy:sx})-F*Ds).applyfunc(S.expand)==S.zeros(16,12)
@functools.cache
def pf(which,ix):
 if not ix:return one
 M=C if which==0 else Cn
 return sum(((-1)**(j+1)*M[ix[0]][ix[j]]*pf(which,ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
assert pf(0,tuple(range(6)))==pf(1,tuple(range(6)))
# The first-six block is triangular by blocks, so Pf(C_first6) is fixed.
pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();H=(k+5)*tau-6*k+6;Hr=(5*k+1)*tau+6*k-6
assert H+Hr==6*(k+1)*tau
assert pc.from_dict({(1-e[0],e[1]):c for e,c in H.to_dict().items()})==Hr
Sbase=k*tau*(k*k-1)*(tau-4)
assert pc.from_dict({(4-e[0],e[1]):c for e,c in Sbase.to_dict().items()})==-Sbase
r={'status':'PASS_GLOBAL_ORIGINAL_J_INVOLUTION_GENERATOR_REFLECTION_C_CONGRUENCE_AND_SELECTED_P_PRESERVATION','generator_permutation':perm,'all144_J_swap_J_components_identity':True,'all144_original_C_congruence_components_equal':True,'congruence_identity':'D(x,y,t)*C(y,x,t,J(x,y,t)v)*D(x,y,t)^transpose=C(x,y,t,v)','first_six_congruence_block_determinant':1,'first_six_block_no_alternating_columns':True,'rank6_and_selected_Punit_preserved_all_closed_coefficients':True,'L_or_flat_six_assumed':False,'double_coefficient_action':'r -> 1/r, kappa -> 1/kappa, tau fixed','H_reflected_curve':str(Hr),'H_and_reflection_disjoint_on_S_base':True,'J_rows':[[str(c)for c in row]for row in J],'D_rows':[[str(c)for c in row]for row in D],'source_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest()for p in [family_path,reflection_path]},'seconds':time.monotonic()-started,'scope':'Exact original generator-permutation transport only. AS exclusion of either curve still requires the independently checked H theorem.'}
r.update(all192_original_generator_frame_transport_components_equal=True,full12_congruence_determinant=1,selected_first_six_Pfaffian_identity_verified_directly=True,base_S_transforms_as_minus_S_over_kappa_fourth=True,reflected_H_equals_kappa_times_H_of_inverse=True)
Path('work/6680_original_reflection_full_transport.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
