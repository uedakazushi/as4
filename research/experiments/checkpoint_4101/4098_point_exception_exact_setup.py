from pathlib import Path
import sys,json,itertools,time,sympy as sp
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
begin=time.monotonic();branch=int(sys.argv[1])if len(sys.argv)>1 else 0;nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,2)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
F=NativeQuadraticFunctionField(H,5)
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
alpha=lf(H.generator);beta=F.generator;im=lf(lh(B(sp.I)));t=alpha*(beta+im)/2;delta=alpha*(1+im*beta)/2
k=alpha*(beta-5*im)/10 if branch==0 else alpha*(2*im-beta)/2;e=delta*beta/5 if branch==0 else delta*alpha;nn=(-t+delta)/2;s=(e-t)/2;f=F.one;r=k-2*e;zero=F.zero;one=F.one
assert not((t*t-7)*k*k+t*(2*t*t-5)*k+t**4-7*t*t+9)
assert not(3*e*e-((t*t-6)+2*t*k-2*k*k))
V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def evalt(q):
 out=zero
 for m,c in q.to_dict().items():
  if m[0]or m[1]:continue
  out+=F(sp.Rational(str(c)))*t**int(m[2])
 return out
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((evalt(fmpq_mpoly(q,pc))*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
frame=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(6,t/2),(9,t/2)]]):
 for row,c in terms:frame[row][col]=c
im=lf(lh(B(sp.I)))
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
nm=0
for candidate_prime in sp.primerange(1009,5000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(2,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)
 if imroots and dmroots and emroots:break
assert emroots and dmroots;imod=int(imroots[0]);dm=int(dmroots[0]);em=int(emroots[0])
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sample(c):return(sh(c.a)+em*sh(c.b))%prime
print('EXACT_POINT_CHART_EXCEPTION_R_READY',branch,time.monotonic()-begin,flush=True)
def matnull(rows,ncols):
 a=[r[:]for r in rows];piv=[];rr=0
 for col in range(ncols):
  choices=[j for j in range(rr,len(a))if sample(a[j][col])]
  if not choices:continue
  j=choices[0];a[rr],a[j]=a[j],a[rr];iv=one/a[rr][col];a[rr]=[v*iv for v in a[rr]]
  for j in range(len(a)):
   if j==rr:continue
   co=a[j][col]
   if co:a[j]=[u-co*v for u,v in zip(a[j],a[rr])]
  piv.append(col);rr+=1
  if rr==len(a):break
 assert all(not c for row in a[rr:]for c in row),'ExactRankReconstruction'
 out=[]
 for j in range(ncols):
  if j in piv:continue
  row=[zero]*ncols;row[j]=one
  for k,i in enumerate(piv):row[i]=-a[k][j]
  assert all(not sum((v*w for v,w in zip(row,raw)),zero)for raw in rows)
  out.append(row)
 return out
up=[zero,one,nn,zero];um=[zero,one,1/nn,zero]
def multmatrix(v):return[[sum((R[4*i+j][col]*v[j]for j in range(4)),zero)for i in range(4)]for col in range(6)]
mu=multmatrix(up);leftann=matnull(list(map(list,zip(*mu))),6);assert len(leftann)==3
constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i]for i in range(4)),zero)for col in range(6)),zero)for k in range(4)]for v in leftann];plane=matnull(constraints,4);assert len(plane)==3;assert all(not row[1]and not row[2]for row in constraints);rr=next(row for row in constraints if row[0]);rho=-rr[3]/rr[0];assert all(not(row[0]*rho+row[3])for row in constraints)
print('EXACT_T_ONE_NIL_COLON_PLANE_READY',time.monotonic()-begin,flush=True)
def eb(c):
 def ep(q):return[[int(m[0]),str(v)]for m,v in q.to_dict().items()]
 return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def enc4(c):return list(map(eb,[c.a.a,c.a.b,c.b.a,c.b.b]))
