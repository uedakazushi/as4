"""Exact numeric flags on both t²=7 fibers; auxiliary cycles may ramify."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
K=s.QQ.algebraic_field(s.I,s.sqrt(2));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2));delta=K.from_sympy(s.I*s.sqrt(2));assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)))==0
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
for sign in [1,-1]:
 label='eta_plus'if sign==1 else'eta_minus';eta=sign*ii*tt;S=(K.one+18*sign*ii)/25;Fr=NativeQuadraticFunctionField(Adapter(),S);rr=Fr.generator;mu=-(tt+3*eta)/20
 def e4(co):
  a,b,c,d=map(eb,co);return Fr(a+eta*b)+rr*Fr(c+eta*d)
 def e8(co):return e4(co[:4])+Fr(delta)*e4(co[4:])
 def mapH(co):return mapB(co.a)+eta*mapB(co.b)
 def mapF(co):return Fr(mapH(co.a))+rr*Fr(mapH(co.b))
 bb=e8(data['point_quadratic']['b']);cc=e8(data['point_quadratic']['c']);D=bb*bb-4*cc;assert D and D.norm();F=NativeQuadraticFunctionField(Fr,D)
 def lift(co):return NativeQuadraticFraction(F,co,Fr.zero)
 def e16(co):return NativeQuadraticFraction(F,e8(co[0]),e8(co[1]))
 points=[[e16(co)for co in row]for row in data['points']];wd0=list(map(mapF,ns['descended']));wd=list(map(lift,wd0));f=mapF(ns['f']);assert f.norm()and mapF(ns['mu'])==Fr(mu)and mapH(ns['S'])==S
 assert points[:2]==[[F.zero,F.one,lift(f*Fr((-tt+delta)/2)),F.zero],[F.zero,F.one,lift(f*Fr((-tt-delta)/2)),F.zero]]
 assert points[4]==[co.conjugate()for co in points[2]]and points[5]==[co.conjugate()for co in points[3]]
 print('T2_ORIGINAL_W_POINTS_SPECIALIZED',label,'SECONDS',time.monotonic()-start,flush=True)
 embedding=None
 for n in range(3205,25000):
  prime=312*n+209
  if not s.isprime(prime):continue
  im=int(s.sqrt_mod(-1,prime,all_roots=True)[0]);tp=int(s.sqrt_mod(2,prime,all_roots=True)[0]);theta=(im+tp)%prime
  def sampleK(co):
   out=0
   for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  try:
   roots=s.sqrt_mod(sampleK(S),prime,all_roots=True)
   if len(roots)!=2:continue
   rm=int(roots[0])
   def sampleFr(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
   roots=s.sqrt_mod(sampleFr(D),prime,all_roots=True)
   if len(roots)!=2:continue
   tm=int(roots[0])
   for co in wd0:sampleFr(co)
   for row in points:
    for co in row:sampleFr(co.a);sampleFr(co.b)
  except (ValueError,ZeroDivisionError):continue
  embedding=[prime,im,tp,theta,rm,tm];break
 assert embedding
 def sample(co):return(sampleFr(co.a)+tm*sampleFr(co.b))%prime
 assert len({tuple(sample(co)for co in row)for row in points[2:]})==4
 relations=[[wd[16*i+j]for j in range(6)]for i in range(16)]
 for j in range(4):
  point=points[2+j];target=points[2+(j+1)%4];MM=[[sum((relations[4*i+l][k]*point[l]for l in range(4)),F.zero)for k in range(6)]for i in range(4)]
  assert all(not sum((target[i]*MM[i][k]for i in range(4)),F.zero)for k in range(6));EE,rank=nmod_mat([[sample(co)for co in row]for row in MM],prime).rref();assert rank==3;cols=[next(k for k in range(6)if EE[i,k])for i in range(3)];det=F.zero
  for perm in itertools.permutations(range(3)):
   term=F((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
   for a,b in enumerate(perm):term*=MM[a+1][cols[b]]
   det+=term
  assert det.norm().norm()
 subsets={int(j):v for j,v in data['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in data['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
 def unit(nn):assert nn.norm(), 'All conjugates of inverse determinant nonzero'
 fil=certify(wd,F,sample,prime,spaces,points,table,int(data['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn.norm()for nn in norms)
 results.append({'case':label,'status':'PASS','eta_sign':sign,'mu':'-(t+3eta)/20','r_square':'(1+18sign*i)/25','point_cycle_distinct_points':4,'filtration':fil,'nonzero_pivot_norms':197,'embedding_for_pivots_only':embedding});Path('work/2430_binary_T2_old_B_finite_flags.json').write_text(json.dumps({'scope':'Exact closedT2flags over QQ(i,sqrt2)[r][theta];all inverse norms checked through both quadratic towers. Wholecandidatecover still pending.','results':results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n');print('PASS T2_OLD_B_FINITE_KOSZUL_FLAG',label,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_T2_OLD_B_FINITE_KOSZUL_FLAGS',time.monotonic()-start,flush=True)
