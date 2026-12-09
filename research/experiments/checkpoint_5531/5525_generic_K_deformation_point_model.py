from pathlib import Path
import sys,time,json,itertools,functools
sys.path.insert(0,'code')
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_K_deformation import build_K_deformation
from first_I_resonant_fzero_uniform_Koszul import null,echelon
st=time.monotonic();m=build_K_deformation('.');F,K,CC,X,Y,T=[m[n]for n in ['F','K','CC','X','Y','T']]
body=Path('code/first_I_K_deformation_discriminant.py').read_text().split(' oldF,oldK,oldCC=')[1].split(' assert uu==-')[0];body='oldF,oldK,oldCC='+body;body='\n'.join(l[1:]if l.startswith(' ')else l for l in body.splitlines());body=body.replace("ks=S.Symbol('k');B=GaussianMultivariateFunctionField(ks)","us,ks=S.symbols('u k');B=GaussianMultivariateFunctionField(us,ks)")
start=body.index(';rad=G(B(S.I))');end=body.index(' @functools.cache')if' @functools.cache'in body else body.index('@functools.cache');body=body[:start]+';uu=G(B(us))\n'+body[end:]
body=body.replace('Rold=[[sum((co*oldCC[j][col]for j,co in L[row]),oldzero)for col in range(6)]for row in range(16)]','LC=[[sum((co*oldCC[j][col]for j,co in L[row]),oldzero)for col in range(12)]for row in range(16)];Rold=[row[:6]for row in LC]')
exec(body)
mask=[0,1,0,1];W=[]
for row,col in itertools.product(range(16),repeat=2):
 a,b=divmod(row,4);c,d=divmod(col,4);v=sum((co*LC[row][j]for j,co in L[col]),oldzero);v=convert(v,3-gw[a]-gw[b]-gw[c]-gw[d])*ep**(mask[a]+mask[b]+mask[c]+mask[d]);assert not v.b;W.append(v.a)
F=B;U=F(us);kk=F(ks);ii=F(S.I);zero,one=F.zero,F.one
print('ALL256_W_GAUSSIAN_TWO_PARAMETER_READY',time.monotonic()-st,flush=True)
B2=[{1:one,4:one},{3:one,12:one},{7:U*U/2,13:U*U/2},{11:one,14:one},{15:one/2},{5:U*U/2}]
CSS=[[sum((ca*cb*W[16*a+b]for a,ca in B2[i].items()for b,cb in B2[j].items()),zero)for j in range(6)]for i in range(6)]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1)**(j+1)*CSS[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));assert P
CI=[[zero]*6 for i in range(6)]
for i,j in itertools.combinations(range(6),2):CI[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]))/P;CI[j][i]=-CI[i][j]
assert all(sum((CSS[i][k]*CI[k][j]for k in range(6)),zero)==F(int(i==j))for i,j in itertools.product(range(6),repeat=2))
R=[[sum((sum((W[16*row+w]*co for w,co in B2[k].items()),zero)*CI[k][j]for k in range(6)),zero)for j in range(6)]for row in range(16)]
assert all(sum((co*R[word][j]for word,co in bb.items()),zero)==F(int(i==j))for i,bb in enumerate(B2)for j in range(6))
print('UNIFORM_APOLAR_B2_READY',time.monotonic()-st,flush=True)
def combine(d,word,co):
 d[word]=d.get(word,zero)+co
 if not d[word]:del d[word]
for sign in [1,-1]:
 B3=[]
 for at,k,scale in [(0,1,one),(2,3,U*U/2),(3,3,one),(1,0,one)]:
  dd={}
  for j in range(6):
   for word,co in B2[j].items():combine(dd,4*word+k,scale*CI[at][j]*co);combine(dd,16*k+word,sign*ii*scale*CI[at][j]*co)
  B3.append(dd)
 gram=[[sum((co*W[4*word+l]for word,co in bb.items()),zero)for l in range(4)]for bb in B3]
 if all(gram[i][j]==F(int(i==j))for i,j in itertools.product(range(4),repeat=2)):break
else:
 print('B3_GRAM',[[str(v)for v in row]for row in gram],flush=True);raise AssertionError('B3_NORMALIZATION')
B4={}
for j in range(6):
 for wa,ca in B2[0].items():
  for wb,cb in B2[j].items():combine(B4,16*wa+wb,CI[j][0]*ca*cb)
assert sum((co*W[word]for word,co in B4.items()),zero)==one
coordinate_data={'representatives':{1:[{j:one}for j in range(4)],2:B2,3:B3,4:[B4]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:R,3:[W[4*j:4*j+4]for j in range(64)],4:[[w]for w in W]}}
print('UNIFORM_ALL_DEGREES_APOLAR_COORDINATES_READY',time.monotonic()-st,flush=True)
from first_I_tzero_Szero_K_all_closed import K_point_quadratic
source=__import__('inspect').getsource(K_point_quadratic);source=source.replace('def K_point_quadratic(F,R,chart):','def generalized_point_quadratic(F,R,chart):').replace('up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]','up=[z,U,-2/kk,z];um=[z,U,-kk,z]');exec(source)
Q,psi,up,um=generalized_point_quadratic(F,R,0)
print('GENERIC_POINT_QUADRATIC_READY',Q is F,time.monotonic()-st,flush=True)
RQ=[[Q(c)for c in row]for row in R]
def nextpoint(v):
 mat=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(mat,4,Q);assert len(ker)==1;v=ker[0];j=next(j for j in [0,3,1,2]if v[j]);return[c/v[j]for c in v]
points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[0]for c in psi];v=first
for j in range(4):points.append(v);v=nextpoint(v)
assert v==first
for pt in [up,um]:
 jj=next(j for j in [0,3,1,2]if pt[j]);assert nextpoint([Q(c)for c in pt])==[Q(c/pt[jj])for c in pt]
assert all(points[j]!=points[k]for j in range(6)for k in range(j))
print('GENERIC_SIX_POINTS_FOUR_CYCLE_EXACT',time.monotonic()-st,flush=True)
