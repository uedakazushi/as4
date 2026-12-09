"""Exact conditional compression of ker(phi); not an actual matrix operation.
Use only after all source/target phi-kernel identities are verified.
"""
from pathlib import Path
import sympy as S,json
k,t=S.symbols('k tau');f=json.load(open('work/8386_split_column_functional_certificate.json'));rows=f['functional_terms'];linear=[r for r in rows if len(r['N'])==2 and all(a==0 for a,b,n in r['N'])];assert len(linear)==2
B,C=linear
A=sum(S.Integer(n)*k**a*t**b for a,b,n in B['N']);Z=sum(S.Integer(n)*k**a*t**b for a,b,n in C['N']);a1=S.expand(A).coeff(t);a0=A.subs(t,0);b1=S.expand(Z).coeff(t);b0=Z.subs(t,0);det=a1*b0-a0*b1;assert det!=0;u=-b1/det;v=a1/det;assert u!=0 and S.expand(u*A+v*Z)==1
# Independently exercise the generic formulas with nontrivial S21 unit factors.
UB=2*k/t;UC=-3*(k+1)/(t-2);fa=(t*t+k+3)/(2*k+1);h=S.cancel((v/u)*UB/UC)
def lift(x,y,z):
 oldB=S.cancel(-(u/UB)*(UC*Z*x+fa*y));oldC=S.cancel(x+h*oldB);return [oldB,oldC,y,z]
def project(old):return [S.cancel(old[1]-h*old[0]),old[2],old[3]]
phi=lambda old:S.cancel(UB*A*old[0]+UC*Z*old[1]+fa*old[2])
X=[k*t+5,k*k+t+7,k+13];Y=[k*k+9,t*t+k+11,k*t+17];V=lift(*X);W=lift(*Y);assert phi(V)==phi(W)==0
assert all(S.cancel(a-b)==0 for a,b in zip(project(V),X))and all(S.cancel(a-b)==0 for a,b in zip(project(W),Y))
r=(k+2)/t;s=(2*k+1)/(t-4);combined=[S.cancel(r*a+s*b)for a,b in zip(V,W)];assert phi(combined)==0 and all(S.cancel(a-r*b-s*c)==0 for a,b,c in zip(project(combined),X,Y))
bad=V.copy();bad[0]+=1;assert phi(bad)!=0
out=dict(status='PASS_CONDITIONAL_KERNEL_COORDINATE_COMPRESSION_BEZOUT_AND_INDEPENDENT_R_SYMBOLIC_CONTROLS_NO_MATRIX_OPERATION',requires='phi(C)=0 for every actual source and every actual target; full input RAW hash binding',linear_functional_row_B=B['word'],linear_functional_row_C=C['word'],a=str(A),b=str(Z),u=str(u),v=str(v),actual_h_scalar=dict(q=str(S.cancel((v/u)*S.Rational(B['q'])/S.Rational(C['q']))),e=[a-b for a,b in zip(B['e'],C['e'])],N=[[0,0,'1']]),projection='keep all coordinates except B; replace coordinate C by C-h*B, h=(v/u)*(U_B/U_C)',inverse_B='B=-(u/U_B)*(U_C*b*Cstar+sum(other f_i x_i))',inverse_C='C=Cstar+h*B',only_known_unit_factors_inverted=True,source_coefficient_circuit_unchanged_by_R_linear_coordinate_map=True,source_target_kernel_identities_not_yet_verified_on_future_G11_matrix=True,native_P_V_W_protocol_not_yet_implemented=True,actual_module_operation_applied=False,independent_controls=['two nontrivial known-unit scaled kernel vectors lift/project exactly','R-linearity with nontrivial S21 rational scalars','altered input fails kernel condition'])
Path('work/8410_dual_kernel_coordinate_compression_lemma.json').write_text(json.dumps(out,indent=2)+'\n');print('DUAL_KERNEL_COORDINATE_COMPRESSION_CONDITIONAL_LEMMA_PASS',u,v)
