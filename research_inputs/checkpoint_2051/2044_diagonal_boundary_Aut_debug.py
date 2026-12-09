import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,LEFT
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
rec=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u,r=s.symbols('u r',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in rec['kernel']]);a,b,c,d=Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
frame=s.Matrix.hstack(*[tensor_quad(Q) for Q in [a*a,b*b,a*c-a*d,a*c-b*c,(u+1)*a*c-b*d,c*d]],*[s.I*Q for Q in WEDGES]);val={0:1,6:r,10:u+1,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
W=(frame*C*frame.T).applyfunc(s.cancel);RR=(frame*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);assert (W-RR*C[:6,:6]*RR.T).applyfunc(s.cancel)==s.zeros(16);print('BOUNDARY_FULL_RANK6_FACTOR_PASS',flush=True)

x,y=s.symbols('x y',nonzero=True);tau=u+1;J=s.Matrix([[0,tau,0,0],[1,0,0,0],[0,0,0,tau],[0,0,1,0]]);fr=list(frame.T.rref()[1]);left=frame[fr,:].inv();print('BOUNDARY_W_DENOMINATORS',sorted({str(s.factor(s.fraction(co)[1])) for co in W}),flush=True)
for name,G in [('torus',s.diag(x,x,y,y)),('combined_swap',J)]:
 image=s.kronecker_product(G,G)*frame;H=(left*image[fr,:]).applyfunc(s.expand);assert (image-frame*H).applyfunc(s.cancel)==s.zeros(16,12);CC=(H*C*H.T).applyfunc(s.cancel);new=[CC[PAIRS[j][0],PAIRS[j][1]] for j in rec['free_rows']];print(name,list(enumerate(new)),flush=True)

for eps,yy in [(1,1),(-1,s.I)]:
 M=s.diag(1,1,yy,yy)*J;subC=C.subs(r,eps/tau**2);image=s.kronecker_product(M,M)*frame;HM=(left*image[fr,:]).applyfunc(s.cancel);trans=(HM*subC*HM.T).applyfunc(s.cancel);new=[trans[PAIRS[j][0],PAIRS[j][1]] for j in rec['free_rows']];print('SPECIAL',eps,list(enumerate(new)),flush=True);diff=(trans-(-eps*yy*tau**2)*subC).applyfunc(s.cancel);print('DIFF',[(divmod(j,12),str(co)) for j,co in enumerate(diff) if co][:10],flush=True)
