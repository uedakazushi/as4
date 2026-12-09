import sys,json,time,itertools
from pathlib import Path
import sympy as s
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
start=time.monotonic();x,r=s.symbols('x r',real=True);local={'x':x,'r':r,'I':s.I};B=GaussianMultivariateFunctionField(x,r);Q=s.QQ_I.frac_field(x,r);raw=json.loads(Path('work/2752_surface_R_W.json').read_text());literal=json.loads(Path('work/2752_surface_point_cover.json').read_text());H1=(x+3*r)*(x*x-r*r)-8;H2=(x+r)*(x-r)**2-8;D=2*r*(x-r)*H1*(H2+16);g=((x+r)*(x-r)**2-8*s.I)/(4*(x-r)**3*(x+r)**2);assert s.cancel(D*g*g-s.sympify(literal['disc'],locals=local))==0;F=NativeQuadraticFunctionField(B,B.from_sympy(D))
def c(expr):return F(B.from_sympy(s.sympify(expr,locals=local)))
ell=-c(literal['b'])/2-c(g)*F.generator/2;P0=[F.one,c(literal['p1_a'])*ell+c(literal['p1_b']),ell,c(literal['tp'])];P1=[F.one,c(literal['q1_a'])*ell+c(literal['q1_b']),c(literal['q2_a'])*ell+c(literal['q2_b']),c(literal['tm'])]
def conj(co):return co.conjugate()
cycle=[P0,P1,list(map(conj,P0)),list(map(conj,P1))];RR=[[c(co)for co in row]for row in raw['R']];wd=[c(co)for co in raw['W']]
for j,p in enumerate(cycle):
 q=cycle[(j+1)%4];assert all(not sum((q[i]*p[k]*RR[4*i+k][ell]for i in range(4)for k in range(4)),F.zero)for ell in range(6));print('ORIGINAL_SURFACE_EXACT_CYCLE_EDGE_PASS',j,time.monotonic()-start,flush=True)
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):co*=M[i][j]
  ans+=co
 return ans
minor=det([[wd[4*j+k]for k in range(4)]for j in range(20,24)]);print('SURFACE_DEGREE3_MINOR',s.factor(B.to_sympy(minor.a),extension=s.I),flush=True);assert not minor.b
serB=lambda co:str(B.to_sympy(co))
Path('work/2753_surface_exact_cycle.json').write_text(json.dumps({'D':str(D),'g':str(g),'points':[[[serB(co.a),serB(co.b)]for co in p]for p in cycle],'degree3_minor':serB(minor.a),'seconds':time.monotonic()-start},separators=(',',':'))+'\n');print('ORIGINAL_SURFACE_FOUR_CYCLE_PASS',time.monotonic()-start,flush=True)
