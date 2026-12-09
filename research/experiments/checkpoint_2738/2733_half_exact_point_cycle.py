"""Lift an algebraic four-cycle at s1/2 and verify every original six-relation edge."""
import sys,json,time,itertools,math
from pathlib import Path
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
start=time.monotonic();literal=json.loads(Path('work/2732_half_point_cover.json').read_text());closed=json.loads(Path('work/2730_half_original_data.json').read_text());t=s.Symbol('unused',real=True);B=GaussianMultivariateFunctionField(t);disc=s.sympify(literal['discriminant'],locals={'I':s.I});z=s.Symbol('z');assert s.Poly(z*z-disc,z,domain=s.QQ_I).is_irreducible
F=NativeQuadraticFunctionField(B,B.from_sympy(disc))
def c(expr):return F(B.from_sympy(s.sympify(expr,locals={'I':s.I})))
p2symbol=s.Symbol('p2');p2= -c(literal['p2_b'])/2+F.generator/2;p1poly=s.Poly(s.sympify(literal['p1'],locals={'p2':p2symbol,'I':s.I}),p2symbol,domain=s.QQ_I);assert p1poly.degree()==1;P0=[F.one,c(p1poly.nth(1))*p2+c(p1poly.nth(0)),p2,c(literal['p3'])];RR=[[c(co)for co in row]for row in closed['R']]
# A split prime only selects pivots and later finite-ideal discovery; exact edges remain characteristic0.
a,b=s.expand(disc).as_real_imag()
def rational_mod(q,p):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,p)%p
for prime in s.primerange(1009,3000):
 if prime%4!=1:continue
 im=int(s.sqrt_mod(-1,prime,all_roots=True)[0]);dm=(rational_mod(a,prime)+im*rational_mod(b,prime))%prime;roots=s.sqrt_mod(dm,prime,all_roots=True)
 if dm and roots:em=int(roots[0]);break
else:raise AssertionError('NoSplitPivotPrime')
def evB(co):
 assert all(not any(mon)for p in [co.real,co.imag,co.den]for mon in p.to_dict())
 real=sum((s.Rational(str(v))for v in co.real.to_dict().values()),s.Integer(0));imag=sum((s.Rational(str(v))for v in co.imag.to_dict().values()),s.Integer(0));den=sum((s.Rational(str(v))for v in co.den.to_dict().values()),s.Integer(0));return(rational_mod(real,prime)+im*rational_mod(imag,prime))*pow(rational_mod(den,prime),-1,prime)%prime
def sample(co):return(evB(co.a)+em*evB(co.b))%prime
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  term=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):term*=M[i][j]
  ans+=term
 return ans
edge_norms=[]
def successor(point):
 equations=[[sum((point[j]*RR[4*i+j][k]for j in range(4)),F.zero)for i in range(4)]for k in range(6)];M=nmod_mat([[sample(co)for co in row]for row in equations],prime);E,rank=M.rref();assert rank==3;piv=[next(j for j in range(4)if E[i,j])for i in range(3)];free=next(j for j in range(4)if j not in piv);T,rank2=nmod_mat([[int(M[i,j])for i in range(6)]for j in piv],prime).rref();assert rank2==3;rows=[next(j for j in range(6)if T[i,j])for i in range(3)];A=[[equations[i][j]for j in piv]for i in rows];D=det(A);assert D.norm();edge_norms.append(D.norm());inverse=[[(-1)**(i+j)*det([[A[aa][bb]for bb in range(3)if bb!=i]for aa in range(3)if aa!=j])/D for j in range(3)]for i in range(3)];rhs=[-equations[i][free]for i in rows];out=[F.zero]*4;out[free]=F.one
 for j,column in enumerate(piv):out[column]=sum((inverse[j][k]*rhs[k]for k in range(3)),F.zero)
 assert all(not sum((row[i]*out[i]for i in range(4)),F.zero)for row in equations)
 j=next(j for j in range(4)if sample(out[j]));out=[co/out[j]for co in out];return out
cycle=[P0]
for step in range(12):
 out=successor(cycle[-1]);print('EXACT_HALF_RELATION_EDGE',step,[sample(co)for co in out],flush=True)
 if out==P0:break
 assert not any(out==point for point in cycle);cycle.append(out)
else:raise AssertionError('NoFiniteCycle')
print('EXACT_HALF_POINT_CYCLE_PASS','length',len(cycle),'embedding',[prime,im,em],'seconds',time.monotonic()-start,flush=True)
def serB(co):
 def scalar(p):return str(sum((s.Rational(str(v))for v in p.to_dict().values()),s.Integer(0)))
 return str(s.cancel((s.sympify(scalar(co.real))+s.I*s.sympify(scalar(co.imag)))/s.sympify(scalar(co.den)),extension=s.I))
def serF(co):return[serB(co.a),serB(co.b)]
Path('work/2733_half_exact_point_cycle.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_CLOSED_POINT_CYCLE_NOT_AS_YET','square':str(disc),'embedding':[int(prime),im,em],'points':[[serF(co)for co in point]for point in cycle],'modular_points':[[sample(co)for co in point]for point in cycle],'edge_norms':[serB(co)for co in edge_norms],'seconds':time.monotonic()-start},indent=2)+'\n')
