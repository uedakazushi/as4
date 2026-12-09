"""Exact numeric flags on both t²=7 fibers; auxiliary cycles may ramify."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
K=s.QQ.algebraic_field(s.I,s.sqrt(2),s.sqrt(3),s.sqrt(7));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(7));delta=K.from_sympy(s.sqrt(3));assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(7)))==0
data=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));memo={};powers={0:K.one}
def power(e):
 if e not in powers:powers[e]=tt**e
 return powers[e]
def poly(terms):
 key=tuple((int(e),str(c))for e,c in terms)
 if key not in memo:memo[key]=sum((K.convert(s.Rational(c))*power(e)for e,c in key),K.zero)
 return memo[key]
def eb(c):
 den=poly(c['den']);assert den;return(poly(c['real'])+ii*poly(c['imag']))/den
def rawpoly(q):return[(int(m[0]),str(c))for m,c in q.to_dict().items()]
def mapB(c):return eb({'real':rawpoly(c.real),'imag':rawpoly(c.imag),'den':rawpoly(c.den)})
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
results=[]
for label,eta,rr,expectedmu in [('eta_positive',3*tt,K.from_sympy(s.I*s.sqrt(6)/6),-tt/4),('eta_negative',-3*tt,K.from_sympy(s.I*s.sqrt(3)/5),-3*tt/20)]:
 def e4(c):
  a,b,c,d=map(eb,c);return a+eta*b+rr*(c+eta*d)
 def e8(c):return e4(c[:4])+delta*e4(c[4:])
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 b=e8(data['point_quadratic']['b']);c=e8(data['point_quadratic']['c']);D=b*b-4*c;collapsed=not D;F=NativeQuadraticFunctionField(Adapter(),K.one if collapsed else D)
 def e16(c):
  a,b=e8(c[0]),e8(c[1]);return F(a)if collapsed else NativeQuadraticFraction(F,a,b)
 points=[[e16(co)for co in row]for row in data['points']];wd=list(map(mapF,ns['descended']));relations=[[wd[16*i+j]for j in range(6)]for i in range(16)];f=mapF(ns['f']);assert f and mapF(ns['mu'])==expectedmu and mapH(ns['S'])==rr*rr
 assert points[:2]==[[F.zero,F.one,F(f*(-tt+delta)/2),F.zero],[F.zero,F.one,F(f*(-tt-delta)/2),F.zero]]
 assert points[4]==[co.conjugate()for co in points[2]]and points[5]==[co.conjugate()for co in points[3]]
 print('T7_ORIGINAL_W_POINTS_SPECIALIZED',label,'AUXILIARY_RAMIFIED',collapsed,'SECONDS',time.monotonic()-start,flush=True)
 embedding=None
 for n in range(5953,9000):
  prime=168*n+1
  if not s.isprime(prime):continue
  im=int(s.sqrt_mod(-1,prime,all_roots=True)[0]);m2=int(s.sqrt_mod(2,prime,all_roots=True)[0]);m3=int(s.sqrt_mod(3,prime,all_roots=True)[0]);m7=int(s.sqrt_mod(7,prime,all_roots=True)[0]);theta=(im+m2+m3+m7)%prime
  def sampleK(co):
   out=0
   for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  try:
   if collapsed:tm=1
   else:
    roots=s.sqrt_mod(sampleK(D),prime,all_roots=True)
    if len(roots)!=2:continue
    tm=int(roots[0])
   assert sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(theta,K.mod.degree()-j,prime)for j,a in enumerate(K.mod.to_list()))%prime==0
   for co in wd:sampleK(co)
   for row in points:
    for co in row:sampleK(co.a);sampleK(co.b)
  except (ValueError,ZeroDivisionError):continue
  embedding=[prime,im,m2,m3,m7,theta,tm];break
 assert embedding
 def sample(co):return(sampleK(co.a)+tm*sampleK(co.b))%prime
 distinct=len({tuple(sample(co)for co in row)for row in points[2:]});assert distinct==(2 if collapsed else 4)
 for j in range(4):
  p=points[2+j];target=points[2+(j+1)%4];MM=[[sum((F(relations[4*i+l][k])*p[l]for l in range(4)),F.zero)for k in range(6)]for i in range(4)]
  assert all(not sum((target[i]*MM[i][k]for i in range(4)),F.zero)for k in range(6));EE,rank=nmod_mat([[sample(co)for co in row]for row in MM],prime).rref();assert rank==3;cols=[next(k for k in range(6)if EE[i,k])for i in range(3)];det=F.zero
  for perm in itertools.permutations(range(3)):
   term=F((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
   for a,b in enumerate(perm):term*=MM[a+1][cols[b]]
   det+=term
  assert det.norm()
 subsets={int(j):v for j,v in data['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in data['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
 fil=certify(wd,F,sample,prime,spaces,points,table,int(data['full']),unit_callback=lambda nn:None);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(norms)
 results.append({'case':label,'status':'PASS','eta':'3t'if label=='eta_positive'else'-3t','mu':'-t/4'if label=='eta_positive'else'-3t/20','r_square':str(K.to_sympy(rr*rr)),'auxiliary_discriminant_zero':collapsed,'point_cycle_distinct_points':distinct,'filtration':fil,'nonzero_pivot_norms':197,'embedding_for_pivots_only':embedding});Path('work/2411_binary_T7_finite_flags.json').write_text(json.dumps({'scope':'Exact closedT7flags;fullcandidatecoverstillpending','results':results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n');print('PASS T7_CLOSED_FINITE_FLAG',label,'POINT_PERIOD',distinct,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_T7_CLOSED_FINITE_KOSZUL_FLAGS',time.monotonic()-start,flush=True)
