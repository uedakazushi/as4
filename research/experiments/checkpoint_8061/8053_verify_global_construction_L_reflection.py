from pathlib import Path
import json,hashlib,sympy as S
x,y,t=S.symbols('x y t');env={'x':x,'y':y,'t':t}
paths=['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json']
f,r=[json.load(open(p))for p in paths]
M=lambda a:S.Matrix([[S.sympify(v.replace('^','**'),locals=env)for v in row]for row in a])
L=M(f['linear_rows']);J=M(r['reflection_T']);A=(L.xreplace({x:y,y:x})*J).applyfunc(S.expand);K=S.Matrix([[0,0,2],[-x/3,-1,-2*y/3],[S.Rational(1,2),0,0]])
assert(A-K*L).applyfunc(S.cancel)==S.zeros(3,12)
assert(K.xreplace({x:y,y:x})*K-S.eye(3)).applyfunc(S.cancel)==S.zeros(3)
assert S.factor(K.det())==1
Z=3*L[1,:]+2*y*L[2,:];Zref=3*A[1,:]+2*x*A[2,:];assert(Zref+Z).applyfunc(S.expand)==S.zeros(1,12)
out=dict(status='PASS_EXACT_GLOBAL_THREE_LINEAR_REFLECTION_MATRIX_AND_ANTI_INVARIANT_COMBINATION',formula='L(y,x,t)*J(x,y,t)=K(x,y,t)*L(x,y,t)',K=[[str(v)for v in row]for row in K.tolist()],all36_polynomial_coefficients_checked=True,involution_all9_entries_checked=True,determinant='1',anti_invariant_combination='3*L1+2*y*L2',anti_invariant_all12_coefficients_checked=True,input_sha256={p:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in paths},closed_L_necessity_claim=False)
Path('work/8053_global_construction_L_reflection_matrix.json').write_text(json.dumps(out,indent=2)+'\n')
print('GLOBAL_L_REFLECTION_AND_ANTI_INVARIANT_ALL48_COEFFICIENTS_PASS')
