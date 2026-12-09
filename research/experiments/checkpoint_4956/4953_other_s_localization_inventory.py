from pathlib import Path
import sys,json,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon,null
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
st=time.monotonic();record=json.load(open('work/4947_other_s_conic_rationalization_verified.json'));zs=S.Symbol('z');B=GaussianMultivariateFunctionField(zs);F=IteratedQuadraticAlgebra(B,2)
def decode(v,K):
 if isinstance(K,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(K,fmpq_mpoly(v['real'],K.context),fmpq_mpoly(v['imag'],K.context),fmpq_mpoly(v['den'],K.context))
 return NativeQuadraticFraction(K,decode(v[0],K.base),decode(v[1],K.base))
Q=IteratedQuadraticAlgebra(F,decode(record['aux_square'],F));W=[decode(v,F)for v in record['W']];R=[[decode(v,F)for v in row]for row in record['R']];points=[[decode(v,Q)for v in row]for row in record['points']];uF=decode(record['u_of_z'],F)
def scalar(c,p):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def ev(v,at,im,roots,p):
 if isinstance(v,GaussianMultivariateFraction):return(scalar(v.real(at),p)+im*scalar(v.imag(at),p))*pow(scalar(v.den(at),p),-1,p)%p
 return(ev(v.a,at,im,roots[:-1],p)+roots[-1]*ev(v.b,at,im,roots[:-1],p))%p
embedding=None
for p in [1009,1033,1049,1097]:
 im=int(S.sqrt_mod(-1,p,all_roots=True)[0]);rm=int(S.sqrt_mod(2,p,all_roots=True)[0])
 for at in range(2,50):
  try:
   qms=S.sqrt_mod(ev(Q.square,at,im,[rm],p),p,all_roots=True)
   if not qms:continue
   roots=[rm,int(qms[0])];sample=lambda v:ev(v,at,im,roots,p)
   if len({tuple(sample(v)for v in row)for row in points})!=6:continue
   for v in W:sample(Q(v))
   embedding=[p,at,im,roots];break
  except(ZeroDivisionError,ValueError):continue
 if embedding:break
assert embedding;print('RATIONALIZED_GOOD_SAMPLE',embedding,time.monotonic()-st,flush=True)
reference=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()}
def unit(v):
 if not full_norm(v):raise NonUnitPivotError('zero norm')

# Outer rank proofs and exact canonical coordinates over F, before auxiliary Q.
Gwords=[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:uF,13:uF},{11:uF,14:uF},{15:F.one},{5:uF}];G=[[row.get(j,F.zero)for j in range(16)]for row in Gwords]
A=[[sum((G[i][k]*R[k][j]for k in range(16)if G[i][k]and R[k][j]),F.zero)for j in range(6)]for i in range(6)]
assert all(A[i][j]==-A[j][i]for i in range(6)for j in range(6))
assert all(R[i][j]==sum((W[16*i+k]*G[j][k]for k in range(16)if W[16*i+k]and G[j][k]),F.zero)for i in range(16)for j in range(6))
@functools.cache
def pfa(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*A[ix[0]][ix[j]]*pfa(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
pa=pfa(tuple(range(6)));assert full_norm(pa);AI=[[F.zero]*6 for _ in range(6)]
for i,j in itertools.combinations(range(6),2):
 v=(-1 if (i+j+1)%2 else 1)*pfa(tuple(k for k in range(6)if k not in [i,j]))/pa;AI[j][i]=v;AI[i][j]=-v
assert all(sum((A[i][k]*AI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i in range(6)for j in range(6))
C2=[[sum((R[i][k]*AI[k][j]for k in range(6)if R[i][k]and AI[k][j]),F.zero)for j in range(6)]for i in range(16)]
print('PASS_OUTER_RANK6_AND_CANONICAL_DEGREE2_COORDINATES',time.monotonic()-st,flush=True)
# Degree3 rows correspond to a positive first-flattening minor by cyclicity.
mm=[[sample(Q(W[64*i+j]))for j in range(64)]for i in range(4)];pivot=0;cols=[]
for col in range(64):
 k=next((k for k in range(pivot,4)if mm[k][col]),None)
 if k is None:continue
 mm[pivot],mm[k]=mm[k],mm[pivot];iv=pow(mm[pivot][col],-1,p);mm[pivot]=[v*iv%p for v in mm[pivot]]
 for k in range(4):
  if k!=pivot:
   co=mm[k][col];mm[k]=[(a-co*b)%p for a,b in zip(mm[k],mm[pivot])]
 cols.append(col);pivot+=1
 if pivot==4:break
assert pivot==4
M3=[[W[4*i+j]for j in range(4)]for i in range(64)];assert all(M3[i][j]==F(S.I)*W[64*j+i]for i in range(64)for j in range(4));B3=[M3[i]for i in cols];aug=[row+[F(int(i==j))for j in range(4)]for i,row in enumerate(B3)];red,piv=echelon(aug,8,F);assert piv==list(range(4));BI=[row[4:]for row in red];assert all(sum((B3[i][k]*BI[k][j]for k in range(4)),F.zero)==F(int(i==j))for i in range(4)for j in range(4))
C3=[[sum((row[k]*BI[k][j]for k in range(4)),F.zero)for j in range(4)]for row in M3];word=next(i for i,v in enumerate(W)if full_norm(v));C4=[[v/W[word]]for v in W];coordinates={1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:C2,3:C3,4:C4};reps={1:[{j:F.one}for j in range(4)],2:Gwords,3:[{j:F.one}for j in cols],4:[{word:F.one}]};data={'representatives':reps,'coordinates':coordinates}
print('PASS_OUTER_RANK4_CYCLIC_AND_CANONICAL_ALL_APOLAR_COORDINATES',cols,word,time.monotonic()-st,flush=True)

# Reuse completed exact inner norms; independently recompute every outer rank unit.
finished=json.load(open('work/4948_rationalized_other_s_finite_Koszul_verified.json'));assert finished['status']=='PASS_RATIONALIZED_RESONANT_OTHER_S_FULL_FINITE_KOSZUL_FILTRATION'
det3=F.zero
for permutation in itertools.permutations(range(4)):
 sign=(-1)**sum(permutation[i]>permutation[j]for i in range(4)for j in range(i+1,4));term=F(sign)
 for i,j in enumerate(permutation):term*=B3[i][j]
 det3+=term
assert full_norm(det3)
from flint import fmpq_poly
polys={}
def put(poly):
 assert poly;polys[str(poly)]=poly
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(v.den)
 else:walk(v.a);walk(v.b)
def normunit(v):
 n=full_norm(v);assert n;walk(n);put(n.real*n.real+n.imag*n.imag)
for v in W+[v for row in R for v in row]+[v for row in points for v in row]+[uF,Q.square]:walk(v)
for degree in coordinates:
 for row in coordinates[degree]:
  for v in row:walk(v)
 for row in reps[degree]:
  for v in row.values():walk(v)
for v in [pa,det3,W[word],uF]:normunit(v)
for v in finished['full_norms']:normunit(decode(v,B))
Dpoly=fmpq_poly([1]);degrees=[]
for poly in polys.values():
 dd=poly.to_dict();degree=max(e[0]for e in dd);ff=fmpq_poly([dd.get((j,),0)for j in range(degree+1)]);degrees.append(ff.degree())
 if ff.degree()==0:continue
 ff=ff/ff.leading_coefficient();sf=ff//ff.gcd(ff.derivative());Dpoly*=sf//Dpoly.gcd(sf)
assert Dpoly.gcd(Dpoly.derivative()).degree()==0
report={'status':'PASS_EXACT_RATIONALIZED_OTHER_S_FINITE_KOSZUL_LOCALIZATION_POLYNOMIAL','degree':Dpoly.degree(),'D_coefficients':list(map(str,Dpoly.coeffs())),'required_polynomial_count':len(polys),'max_required_polynomial_degree':max(degrees),'inner_norms':len(finished['full_norms']),'outer_units':['alternating6_Pfaffian','degree3_4minor_determinant','top_coefficient','u(z)'],'all_original_coordinate_and_point_denominators_supported':True,'seconds':time.monotonic()-st};Path('work/4953_other_s_localization_inventory_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['degree'],report['required_polynomial_count'],report['max_required_polynomial_degree'],report['seconds'],flush=True)
