import json,sys,time,sympy as s
from pathlib import Path
from itertools import permutations,combinations
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
start=time.monotonic();q,t=s.symbols('q s');loc={'q':q,'s':t};K=GaussianMultivariateFunctionField(q,t);rec=json.loads(Path('work/1594_lambda3_b_stable_native_reconstruction_report.json').read_text())['coordinates'];co={key:K.from_sympy(s.sympify(text,locals=loc))for key,text in rec.items()};P,Q=co['a_quadratic_linear'],co['a_quadratic_constant'];L=P*P/4-Q;F=NativeQuadraticFunctionField(K,L);X=F.generator;A=-F(P)/2+X;p=[A,F(co['b_linear'])*A+F(co['b_constant']),F(co['c']),F.one];original=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());R=[[F(K.from_sympy(s.sympify(text,locals=loc)))for text in row]for row in original['R']];print('NATIVE_POINT_AND_RELATION_INPUT_READY',time.monotonic()-start,flush=True)
prime=73;ii=27 # sqrt(-1)=27 mod73
assert ii*ii%prime==prime-1

def modpoly(poly):
 return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*2**mon[0]*3**mon[1]for mon,co in poly.to_dict().items())%prime

def modbase(co):return(modpoly(co.real)+ii*modpoly(co.imag))*pow(modpoly(co.den),-1,prime)%prime
# Select a legitimate root at the discovery fiber, without using it as proof.
Lv=modbase(L);xs=int(s.sqrt_mod(Lv,prime));assert xs*xs%prime==Lv

def sample(co):return(modbase(co.a)+xs*modbase(co.b))%prime

def det(M):
 n=len(M)
 if n==0:return F.one
 out=F.zero
 for perm in permutations(range(n)):
  term=F.one
  for j,k in enumerate(perm):term*=M[j][k]
  inversions=sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n));out+=-term if inversions%2 else term
 return out

def multiplication(point):return [[sum((point[k]*R[4*i+k][j]for k in range(4)),F.zero)for i in range(4)]for j in range(6)]
M=multiplication(p);aug=[row+[sum((p[k]*R[4*k+1][j]for k in range(4)),F.zero)]for j,row in enumerate(M)]
rows=next(rr for rr in combinations(range(6),3)if nmod_mat([[sample(M[j][k])for k in range(4)]for j in rr],prime).rank()==3)
cols=next(cc for cc in combinations(range(4),3)if nmod_mat([[sample(M[j][k])for k in cc]for j in rows],prime).rank()==3)
B=[[M[j][k]for k in cols]for j in rows];Delta=det(B);assert Delta
adj=[[(-1 if(i+j)%2 else 1)*det([[B[row][col]for col in range(3)if col!=i]for row in range(3)if row!=j])for j in range(3)]for i in range(3)]
for i in range(6):
 for j in range(5):
  reconstructed=sum((aug[i][cols[a]]*adj[a][b]*aug[rows[b]][j]for a in range(3)for b in range(3)),F.zero)
  assert not(Delta*aug[i][j]-reconstructed),('Rankreconstruction',i,j)
 print('QQI_QS_QUADRATIC_POINT_AUGMENTED_IDENTITY_ROW_PASS',i,time.monotonic()-start,flush=True)
ann=[(-1 if col%2 else 1)*det([[M[j][k]for k in range(4)if k!=col]for j in rows])for col in range(4)]
assert any(ann)
assert all(not sum((M[j][k]*ann[k]for k in range(4)),F.zero)for j in range(6))
# Pairing ann(p)=s, ann(r)=q follows also after the exact quadratic involution.
root_minus=[x.conjugate()for x in p];s_point=ann;q_point=[x.conjugate()for x in ann]
for left,right in[(s_point,p),(q_point,root_minus),(root_minus,s_point),(p,q_point)]:
 for j in range(6):assert not sum((left[a]*right[b]*R[4*a+b][j]for a in range(4)for b in range(4)),F.zero)
print('QQI_QS_ALL_FOUR_CYCLE_ZERO_PRODUCTS_PASS',time.monotonic()-start,flush=True)

output=[]
for label,point in [('p',p),('r',root_minus),('s',s_point),('q',q_point)]:
 normed=[co/point[3]for co in point];row=[]
 for co in normed:
  item={part:s.sstr(s.factor(K.to_sympy(getattr(co,part)),extension=s.I))for part in('a','b')};row.append(item)
 print('NORMALIZED_EXACT_POINT',label,row,flush=True);output.append({'name':label,'point':row})
Path('work/1605_lambda3_normalized_exact_points_report.json').write_text(json.dumps({'scope':'GenericexactQQI(q,s)quadraticpointcoordinatesonly;uniformunitsunverified','square':s.sstr(K.to_sympy(L)),'points':output},indent=2)+'\n')
