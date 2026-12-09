import sys,json,time,itertools
from pathlib import Path
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
start=time.monotonic();x=s.Symbol('x',real=True);B=GaussianMultivariateFunctionField(x);Q=s.QQ_I.frac_field(x);cv=json.loads(Path('work/2743_curve_point_cover.json').read_text());raw=json.loads(Path('work/2740_curve_R_W.json').read_text());closed=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_half_AS4.json').read_text());D=-2*(x+1)*(x**3-3*x*x-x-5)*(x**3+x*x-x+7);F=NativeQuadraticFunctionField(B,B.from_sympy(D));disc=s.sympify(cv['disc'],locals={'x':x,'I':s.I});g=(x**3+x*x-x-1-8*s.I)/(4*(x-1)**2*(x+1)**3);assert s.cancel(disc-D*g*g)==0
prime,im,oldem=closed['embedding'];em=int(oldem)*7*pow(8,-1,prime)%prime;at=pow(2,-1,prime)
def rat(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def evpoly(poly):return sum(rat(s.Rational(str(co)))*pow(at,mon[0],prime)for mon,co in poly.to_dict().items())%prime
def evB(c):return(evpoly(c.real)+im*evpoly(c.imag))*pow(evpoly(c.den),-1,prime)%prime
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
assert(em*em-evB(B.from_sympy(D)))%prime==0
def c(expr):return F(B.from_sympy(s.sympify(expr,locals={'x':x,'I':s.I})))
ell=-c(cv['b'])/2+c(g)*F.generator/2;P0=[F.one,c(cv['p1_a'])*ell+c(cv['p1_b']),ell,c(cv['tp'])];RR=[[c(co)for co in row]for row in raw['R']];wd=[c(co)for co in raw['W']]
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  term=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):term*=M[i][j]
  ans+=term
 return ans
edge_norms=[]
def successor(point):
 equations=[[sum((point[j]*RR[4*i+j][k]for j in range(4)),F.zero)for i in range(4)]for k in range(6)];M=nmod_mat([[sample(co)for co in row]for row in equations],prime);E,rank=M.rref();assert rank==3;piv=[next(j for j in range(4)if E[i,j])for i in range(3)];free=next(j for j in range(4)if j not in piv);T,rank2=nmod_mat([[int(M[i,j])for i in range(6)]for j in piv],prime).rref();assert rank2==3;rows=[next(j for j in range(6)if T[i,j])for i in range(3)];A=[[equations[i][j]for j in piv]for i in rows];dd=det(A);assert dd.norm();edge_norms.append(dd.norm());inverse=[[(-1)**(i+j)*det([[A[aa][bb]for bb in range(3)if bb!=i]for aa in range(3)if aa!=j])/dd for j in range(3)]for i in range(3)];rhs=[-equations[i][free]for i in rows];out=[F.zero]*4;out[free]=F.one
 for j,column in enumerate(piv):out[column]=sum((inverse[j][k]*rhs[k]for k in range(3)),F.zero)
 assert all(not sum((row[i]*out[i]for i in range(4)),F.zero)for row in equations)
 j=next(j for j in range(4)if sample(out[j]));return[co/out[j]for co in out]
cycle=[P0]
for step in range(4):
 out=successor(cycle[-1]);print('EXACT_CURVE_EDGE',step,[sample(c)for c in out],time.monotonic()-start,flush=True)
 if out==P0:break
 assert not any(out==point for point in cycle);cycle.append(out)
assert len(cycle)==4 and out==P0
serB=lambda co:str(s.factor(B.to_sympy(co),extension=s.I))
def serF(co):return[serB(co.a),serB(co.b)]
Path('work/2744_curve_exact_cycle.json').write_text(json.dumps({'D':str(D),'g':str(g),'embedding':[int(prime),im,em,at],'points':[[serF(c)for c in point]for point in cycle],'edge_norms':[serB(c)for c in edge_norms],'seconds':time.monotonic()-start},indent=2)+'\n');print('EXACT_CURVE_FOUR_CYCLE_PASS',time.monotonic()-start,flush=True)
