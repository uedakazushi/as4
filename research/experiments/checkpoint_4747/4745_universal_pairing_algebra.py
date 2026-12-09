from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('x','y','t'));zero=pc.constant(0);one=pc.constant(1)
r=json.load(open('work/4744_universal_quadric_linear_syzygies.json'));Hs=[[[fmpq_mpoly(s,pc) for s in row[15*i:15*i+15]] for i in range(15)] for row in r['self_dual_pairing_entry_polynomials']];H=Hs[1];n=15
B=[H[i][:]+[one if i==j else zero for j in range(n)] for i in range(n)];den=one;swaps=[]
for k in range(n):
 candidates=[i for i in range(k,n) if B[i][k]];assert candidates
 row=min(candidates,key=lambda i:len(B[i][k].to_dict()));
 if row!=k:B[k],B[row]=B[row],B[k];swaps.append([k,row])
 pivot=B[k][k]
 for i in range(n):
  if i==k:continue
  a=B[i][k]
  for j in range(2*n):
   if j==k:continue
   value=pivot*B[i][j]-a*B[k][j]
   B[i][j]=value//den
   assert B[i][j]*den==value
  B[i][k]=zero
 den=pivot
 print('FRACTION_FREE_INVERSE_STEP',k,len(pivot.to_dict()),time.monotonic()-st,flush=True)
D=B[0][0];assert D and all(B[i][j]==(D if i==j else zero) for i in range(n) for j in range(n));Adj=[row[n:] for row in B]
def mul(A,B):return [[sum((A[i][k]*B[k][j] for k in range(len(B))),zero) for j in range(len(B[0]))] for i in range(len(A))]
for A,Bb in [(H,Adj),(Adj,H)]:
 C=mul(A,Bb);assert all(C[i][j]==(D if i==j else zero) for i in range(n) for j in range(n))
print('PASS_UNIVERSAL_POLYNOMIAL_TWO_SIDED_INVERSE',str(D),time.monotonic()-st,flush=True)
T=[mul(Adj,A) for A in Hs]
assert all(T[1][i][j]==(D if i==j else zero) for i in range(n) for j in range(n))
for i,j in itertools.combinations(range(3),2):assert mul(T[i],T[j])==mul(T[j],T[i])
print('PASS_UNIVERSAL_COMMUTATION',time.monotonic()-st,flush=True)
# All products are recovered from three scalar coordinate equations, then verified in all 225 entries.
coords=[(0,0),(0,1),(0,2)];import sympy as sp
# Search nonzero 3x3 determinant, without rational-function matrix inversion.
def det3(A):return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])
from flint import nmod_mat
p=1000000007
def ev(a):return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*2**e[0]*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
G=nmod_mat([[ev(T[k][i][j]) for i in range(n) for j in range(n)] for k in range(3)],p);RR,rk=G.rref();assert rk==3;idx=[next(j for j in range(225) if RR[i,j]) for i in range(3)];coords=[divmod(j,15) for j in idx];A=[[T[k][i][j] for k in range(3)] for i,j in coords];det=det3(A);assert det;records=[]
for i,j in itertools.combinations_with_replacement(range(3),2):
 C=mul(T[i],T[j]);b=[C[a][b] for a,b in coords];numer=[]
 for k in range(3):
  R=[row[:] for row in A]
  for a in range(3):R[a][k]=b[a]
  numer.append(det3(R))
 assert all(det*C[a][b]==sum((numer[k]*T[k][a][b] for k in range(3)),zero) for a in range(15) for b in range(15))
 records.append({'left':i,'right':j,'numerators':list(map(str,numer))});print('PASS_UNIVERSAL_PRODUCT_CLOSURE',i,j,time.monotonic()-st,flush=True)
report={'status':'PASS_UNIVERSAL_QQ_XYT_THREE_DIMENSIONAL_COMMUTATIVE_PAIRING_ALGEBRA','inverse_denominator':str(D),'inverse_numerator_matrix':[[str(v) for v in row] for row in Adj],'chosen_invertible_pairing_index':1,'basis_T_numerators':[[[str(v) for v in row] for row in A] for A in T],'product_coordinates':coords,'product_denominator':str(det),'products':records,'limitations':'Etaleness and identification with family cubic cover not yet proved; no full M4 source rank upper','seconds':time.monotonic()-st};Path('work/4745_universal_pairing_algebra.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
