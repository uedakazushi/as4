from pathlib import Path
import sympy as S,json
A,B,c,d=S.symbols('a1 a2 b1 b2');I=S.eye(4)
# Source vector order: C1,C2,Z0,Z1. Each update has its own coefficient one.
ops=[(2,{0:A,1:B}),(0,{2:-c}),(1,{2:-d}),(3,{0:-d,1:c}),(0,{3:B}),(1,{3:-A})]
steps=[];M=I
for key,weights in ops:
 E=S.eye(4)
 for b,w in weights.items():E[key,b]=w
 assert E.det()==1;steps.append(E);M=E*M
assert S.expand(M.det())==1
inverse=I
for E in reversed(steps):inverse=E.inv()*inverse
assert(inverse*M-I).applyfunc(S.expand)==S.zeros(4)
G=S.groebner([A*c+B*d-1],A,B,c,d)
expected=S.Matrix([[0,0],[0,0],[A,B],[-d,c]])
for i in range(4):
 for j in range(2):assert G.reduce(S.expand(M[i,j]-expected[i,j]))[1]==0
X,Y=S.symbols('X Y');assignment={A:1-X*Y,B:Y**2,c:1+X*Y,d:X**2};assert S.expand((A*c+B*d).subs(assignment))==1
C=S.Matrix([X+2,Y+3,0,0]);out=(M.subs(assignment)*C).applyfunc(S.expand);assert out[0]==out[1]==0
assert S.expand(out[2]-((1-X*Y)*(X+2)+Y**2*(Y+3)))==0
assert S.expand(out[3]-(-X**2*(X+2)+(1+X*Y)*(Y+3)))==0
bad=dict(assignment);bad[A]+=1;wrong=(M.subs(bad)*C).applyfunc(S.expand);assert wrong[0]!=0 or wrong[1]!=0
# Arbitrary nonzero auxiliary coordinates still have the exact elementary inverse.
full=S.Matrix([X+2,Y+3,X+Y,X-Y]);assert(inverse.subs(assignment)*M.subs(assignment)*full-full).applyfunc(S.expand)==S.zeros(4,1)
r=dict(status='PASS_SIX_ORDERED_SOURCE_ELEMENTARY_STEPS_TWO_ZERO_AUXILIARY_COMPLETION_GENERAL_COMMUTATIVE_RING_LEMMA',elementary_steps=len(ops),source_AXPY_summands=sum(len(w)for _,w in ops),full_4x4_determinant_identically_one_without_Bezout_assumption=True,explicit_reverse_elementary_inverse_verified=True,all_eight_zero_auxiliary_output_coefficients_reduced_mod_Bezout_identity=True,nonunit_Cohn_weights_example_all_four_source_outputs_verified=True,tampered_Bezout_weight_rejected_by_actual_nonzero_output=True,nonzero_auxiliaries_preserve_invertibility_but_no_false_zero_claim=True,unknown_polynomial_inverse_used=False,native_actual_AS4_transform_implemented=False,formal_AS_claim_count_unchanged=791)
Path('work/8099_two_source_completion_algebra_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
