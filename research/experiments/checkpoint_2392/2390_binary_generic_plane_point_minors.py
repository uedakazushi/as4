"""Original point minors on the exactly constructed mixed nil-colon plane."""
import sys,json,gzip,itertools,time,hashlib
from pathlib import Path
sys.path.insert(0,'code')
source=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py').read_text();exec(compile(source[:source.index('class CubicAlgebra:')],'code/generic_family_field_definition','exec'))
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
begin=time.monotonic();data=json.loads(gzip.decompress(Path('work/2388_binary_generic_nil_colon_plane.json.gz').read_bytes()))
def dp(poly):return B.context.from_dict({(e,):fmpq(c)for e,c in poly})
def db(c):return GaussianMultivariateFraction(B,dp(c['real']),dp(c['imag']),dp(c['den']),False)
def df(c):
 aa,bb,cc,dd=map(db,c);return NativeQuadraticFraction(F,NativeQuadraticFraction(H,aa,bb),NativeQuadraticFraction(H,cc,dd))
G=NativeQuadraticFunctionField(F,F(B(t*t-4)))
def lift(c):return NativeQuadraticFraction(G,c,F.zero)
rho=NativeQuadraticFraction(G,df(data['rho'][0]),df(data['rho'][1]));R=[[lift(df(c))for c in row]for row in data['primitive_relation_image']]
zero=(0,0)
def add(a,b):
 out=dict(a)
 for m,c in b.items():
  cc=out.get(m,G.zero)+c
  if cc:out[m]=cc
  elif m in out:del out[m]
 return out
def mul(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   m=(ma[0]+mb[0],ma[1]+mb[1]);cc=out.get(m,G.zero)+ca*cb
   if cc:out[m]=cc
   elif m in out:del out[m]
 return out
def sc(a,c):return{m:v*c for m,v in a.items()if v*c}
point=[{zero:G.one},{(1,0):G.one},{(0,1):G.one},{zero:rho}]
M=[[{}for j in range(6)]for i in range(4)]
for i in range(4):
 for j in range(6):
  q={}
  for k in range(4):
   if R[4*i+k][j]:q=add(q,sc(point[k],R[4*i+k][j]))
  M[i][j]=q
def comps(c):return[c.a.a.a,c.a.a.b,c.a.b.a,c.a.b.b,c.b.a.a,c.b.a.b,c.b.b.a,c.b.b.b]
def primitive(q):
 den=B.polynomial_one
 for c in q.values():
  for b in comps(c):den=den*(b.den//den.gcd(b.den))
 common=B.polynomial_zero
 for c in q.values():
  for b in comps(c):
   common=common.gcd(b.real*(den//b.den));common=common.gcd(b.imag*(den//b.den))
 if not common:return q
 scale=G(GaussianMultivariateFraction(B,den,B.polynomial_zero,common));return sc(q,scale)
wedge={():{zero:G.one}}
for i in range(4):
 out={}
 for cc in itertools.combinations(range(6),i+1):
  q={}
  for k,j in enumerate(cc):
   if wedge.get(cc[:k]+cc[k+1:])and M[i][j]:q=add(q,sc(mul(wedge[cc[:k]+cc[k+1:]],M[i][j]),G(-1 if(i+k)%2 else 1)))
  if q:out[cc]=q
 wedge=out;print('ORIGINAL_PLANE_EXTERIOR_ROW_READY',i+1,'POLYS',len(wedge),'SECONDS',time.monotonic()-begin,flush=True)
assert len(wedge)==15
minors=[]
for k,(cc,q)in enumerate(wedge.items()):
 qq=primitive(q);minors.append((cc,qq));print('PLANE_MINOR_PRIMITIVE_READY',k,'MONOMS',len(qq),'SECONDS',time.monotonic()-begin,flush=True)
def ep(poly):return[[int(m[0]),str(c)]for m,c in poly.to_dict().items()]
def eb(c):return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def encode(c):return list(map(eb,comps(c)))
report={'status':'PREPARED_EXACT_ORIGINAL_MINORS_NOT_SOLVED','scope':'Original15maximalpointminors restricted to exact generic nil-colon plane; still need exact point quadratic/4cycle/filtration.','minors':[[list(cc),[[list(m),encode(c)]for m,c in sorted(q.items())]]for cc,q in minors],'plane_dependency_sha256':hashlib.sha256(Path('work/2388_binary_generic_nil_colon_plane.json.gz').read_bytes()).hexdigest(),'elapsed_seconds':time.monotonic()-begin}
raw=json.dumps(report,separators=(',',':')).encode();out=Path('work/2390_binary_generic_plane_point_minors.json.gz');out.write_bytes(gzip.compress(raw,9,mtime=0));print('EXACT_PLANE_MINORS_CACHED','BYTES',out.stat().st_size,'SECONDS',time.monotonic()-begin,flush=True)
