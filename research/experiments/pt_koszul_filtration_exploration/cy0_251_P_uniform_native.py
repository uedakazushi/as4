"""Universal P bilinear checks; apolar Frobenius model avoids dual elimination."""
import sys,json,itertools,sympy as s
sys.path.insert(0,'code')
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import quotient
from cy_four_simple_rank_two_exact import to_sympy,strip_known_units
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
la,x,g,U,Km,A,B,C,J,D,R=setup();r=s.symbols('r');ap=2*la**2+2*la+1;bp=2*la+1;dp=ap-bp*r;ep=(la+1)*r-ap;fp=ap*r-2*la*ap-1
RR=R.subs(normal(la,r,x,g,1),simultaneous=True).applyfunc(s.cancel);K=GaussianField([la,r]);allowed=[la,la+1,r-1,ap,dp,ep,fp];up=[K.base.from_sympy(v).n for v in allowed]
rr=[[K.from_sympy(RR[i,j]) for j in range(6)] for i in range(16)]
def unit(v):
 if not v:return False
 norm=v.a*v.a+v.b*v.b;small=strip_known_units(norm,up)
 return small.n.is_constant() and small.d.is_constant()
def regular(v):return all(strip_known_units(K.base.one/f,up).d.is_constant() for f in [v.a,v.b] if f) # unused; denominators checked directly below
for row in rr:
 for v in row:
  assert all(strip_known_units(K.base(f.d)/K.base.one,up).n.is_constant() for f in []) # checks below use polynomial gcds
  for f in [v.a,v.b]:
   de=f.d
   for u in up:
    while not (co:=de.gcd(u)).is_constant():de=de//co
   assert de.is_constant()
def transpose(m):return [list(row) for row in zip(*m)]
def mul(a,b):return [[sum((a[i][k]*b[k][j] for k in range(len(b))),K.zero) for j in range(len(b[0]))] for i in range(len(a))]
def det(matrix):
 rows=[list(row) for row in matrix];n=len(rows);value=K.one
 for col in range(n):
  indices=[j for j in range(col,n) if rows[j][col]]
  if not indices:return K.zero
  j=indices[0]
  if j!=col:rows[j],rows[col]=rows[col],rows[j];value=-value
  pivot=rows[col][col];value=value*pivot
  for j in range(col+1,n):
   if not rows[j][col]:continue
   ratio=rows[j][col]/pivot
   for k in range(col+1,n):rows[j][k]=rows[j][k]-ratio*rows[col][k]
   rows[j][col]=K.zero
 return value

def sample(v):
 p=101;ii=10
 def term(f):
  q=f.n(2,2)/f.d(2,2);return int(q.p)*pow(int(q.q),-1,p)%p
 return (term(v.a)+ii*term(v.b))%p

def numeric_det(rows):
 rows=[list(row) for row in rows];out=1;p=101
 for col in range(len(rows)):
  indices=[j for j in range(col,len(rows)) if rows[j][col]]
  if not indices:return 0
  j=indices[0]
  if j!=col:rows[j],rows[col]=rows[col],rows[j];out=-out
  pivot=rows[col][col];out=out*pivot%p;iv=pow(pivot,-1,p)
  for j in range(col+1,len(rows)):
   co=rows[j][col]*iv%p
   for k in range(col+1,len(rows)):rows[j][k]=(rows[j][k]-co*rows[col][k])%p
 return out%p

def universal_rank(matrix,rank,label):
 data={i:{j:v for j,v in enumerate(row) if v} for i,row in enumerate(matrix)}
 coord,free,piv=quotient(data,len(matrix[0]),K);assert len(piv)==rank
 values=[[sample(v) for v in row] for row in matrix];checked=[]
 for rows in itertools.combinations(range(len(matrix)),rank):
  for cols in itertools.combinations(range(len(matrix[0])),rank):
   if not numeric_det([[values[i][j] for j in cols] for i in rows]):continue
   value=det([[matrix[i][j] for j in cols] for i in rows]);checked.append((rows,cols))
   if unit(value):
    norm=value.a*value.a+value.b*value.b
    print('UNIFORM_RANK',label,rank,'TRIAL',len(checked),'NORM',s.factor(to_sympy(norm,K.base.variables)),flush=True)
    return {'rank':rank,'rows':rows,'columns':cols,'norm':str(to_sympy(norm,K.base.variables))}
   if len(checked)%10==0:print('NONUNIT_MINORS',label,len(checked),flush=True)
 raise AssertionError((label,'no single universal unit minor',len(checked)))
axes=[[K.one if i==j else K.zero for j in range(4)] for i in range(4)]
w=[1,0,8*la*(-1+s.I)/(2*la+1+s.I),-8*(1+s.I)*(la+1)/(2*la+1+s.I)]
z=[1,-8*s.I*(2*la+1+s.I)/(2*la+1-s.I),8*la*(1+s.I)/(2*la+1-s.I),0]
w=[K.from_sympy(s.sympify(v)) for v in w];z=[K.from_sympy(s.sympify(v)) for v in z]
AA=[axes[0],axes[1]];BB=[axes[2],axes[3]];CC=[w,axes[1]];DD=[z,axes[3]]
def product(v,left=True):return [[sum((v[i]*rr[4*i+j if left else 4*j+i][k] for i in range(4)),K.zero) for k in range(6)] for j in range(4)]
def ideal2(W):return [row for v in W for row in product(v)]
report={}
for i,v in enumerate(axes):
 for left in [True,False]:report[str(i)+str(left)]=universal_rank(product(v,left),3,str(i)+str(left))
for tag,W in [('A',AA),('B',BB),('C',CC),('D',DD)]:report[tag]=universal_rank(ideal2(W),5,tag)
for tag,Jv,v,plane in [('A',axes[0],axes[1],CC),('C',axes[1],w,BB),('B',axes[2],axes[3],DD),('D',axes[3],z,AA)]:
 matrix=product(Jv)+mul(plane,product(v));data={i:{j:a for j,a in enumerate(row) if a} for i,row in enumerate(matrix)}
 _,_,piv=quotient(data,6,K);assert len(piv)==3
 print('COLON_INCLUSION',tag,'PASS',flush=True)
qA=s.Matrix([[0,0,0,0],[0,0,0,0],[-16*la*(la+1)/dp,2*s.I*la*(la+1)/dp,0,0],[-8*s.I,1,0,0]])
qB=s.Matrix([[0,0,16*la*(la+1)/dp,-8*s.I],[0,0,-2*s.I*la*(la+1)/dp,1],[0,0,0,0],[0,0,0,0]])
LU=(U.T*U).inv()*U.T
for q in [qA,qB]:
 vv=q.reshape(16,1);co=LU*vv;assert (RR*co-vv).applyfunc(s.cancel)==s.zeros(16,1)
assert s.cancel(qA[[2,3],[0,1]].det()+32*la*(la+1)/dp)==0
assert s.cancel(qB[[0,1],[2,3]].det()-32*la*(la+1)/dp)==0
print('P_RANK_TWO_FORMS_PASS',flush=True)
# Concise cyclic quartic -> apolar Frobenius algebra14641 at every parameter.
assert (LU*RR).applyfunc(s.cancel)==s.eye(6)
assert all(s.cancel((RR[4*i+j,k]+RR[4*j+i,k])/2-U[4*i+j,k])==0 for i in range(4) for j in range(4) for k in range(6))
aa=[[K.from_sympy(A[i,j]) for j in range(6)] for i in range(6)];W=mul(mul(rr,aa),transpose(rr))
for i,j,k,l in itertools.product(range(4),repeat=4):assert W[4*i+j][4*k+l]==-W[4*l+i][4*j+k]
contractions=s.Matrix([[U[4*i+j,k] for i in range(4)] for j in range(4) for k in range(6)]);assert contractions.rank()==4
print('P_CYCLIC_APOLAR_CONCISENESS_PASS',flush=True)
json.dump(report,open('work/251_P_uniform_native.json','w'),indent=2)
print('P_ALL_UNIVERSAL_BILINEAR_AND_APOLAR_CHECKS_PASS',flush=True)
