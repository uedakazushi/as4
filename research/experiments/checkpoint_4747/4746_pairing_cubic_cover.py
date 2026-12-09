from pathlib import Path
import json,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();r=json.load(open('work/4745_universal_pairing_algebra.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();z=pc.constant(0);o=pc.constant(1);D=fmpq_mpoly(r['inverse_denominator'],pc);N=[[[fmpq_mpoly(v,pc) for v in row] for row in M] for M in r['basis_T_numerators']];n=15

def mul(A,B):return [[sum((A[i][k]*B[k][j] for k in range(n)),z) for j in range(n)] for i in range(n)]
A,B=N[0],N[2];AA=mul(A,A);AB=mul(A,B);BB=mul(B,B)
for i in range(n):
 for j in range(n):
  I=o if i==j else z
  assert 20*AA[i][j]==10*y*D*A[i][j]-5*x*D**2*I-2*D*B[i][j]
  assert 4*AB[i][j]==-5*D**2*I
  assert 4*BB[i][j]==50*D*A[i][j]-25*y*D**2*I-10*x*D*B[i][j]
C=[[2*v for v in row] for row in A];CC=mul(C,C);CCC=mul(CC,C)
assert all(CCC[i][j]-y*D*CC[i][j]+x*D**2*C[i][j]-D**3*(o if i==j else z)==z for i in range(n) for j in range(n))
tr=sum((C[i][i] for i in range(n)),z);tr2=sum((CC[i][i] for i in range(n)),z);assert tr==5*y*D and tr2==5*(y*y-2*x)*D**2
# These explicit polynomial identities identify all structure constants, independently of the earlier Cramer solver.
Delta=x*x*y*y-4*x**3-4*y**3+18*x*y-27
report={'status':'PASS_UNIVERSAL_QQ_XYT_PAIRING_ALGEBRA_IS_FAMILY_CUBIC_COVER','coefficient_ring':'QQ[x,y,t,1/(xy)]','basis':'I,A=H1^-1 H0,B=H1^-1 H2','multiplication_table':{'A^2':'y/2*A-x/4*I-1/10*B','A*B':'-5/4*I','B^2':'25/2*A-25*y/4*I-5*x/2*B'},'cubic_generator':'h=2*A','cubic':'h^3-y*h^2+x*h-1','explicit_inverse':'h^-1=-2/5*B','all225_polynomial_cubic_entries_zero':True,'trace_h':'5*y','trace_h_squared':'5*(y^2-2*x)','cubic_discriminant':str(Delta),'generic_characteristic_polynomial':'(h^3-y*h^2+x*h-1)^5','characteristic_polynomial_proof':'Over the separable splitting field, the cubic identity diagonalizes h. Total dimension 15 and the first two trace identities give the three eigenvalue multiplicities uniquely by a nonsingular Vandermonde matrix; all are 5.','irreducibility_proof':'h^3-y*h^2+x*h-1 is primitive and degree one in x over QQ[y,h]. Coefficient h and constant h^3-y*h^2-1 are coprime, so it is irreducible in QQ[x,y,h], hence in QQ(x,y,t)[h] by Gauss.','scope':'Universal polynomial identities, generic multiplicity-five cubic module; no full source M4 rank upper or full AS4 classification asserted','source_sha256':hashlib.sha256(Path('work/4745_universal_pairing_algebra.json').read_bytes()).hexdigest(),'seconds':time.monotonic()-st};Path('work/4746_pairing_cubic_cover.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
