"""Exact finite Koszul flag at the ramified closed fiber t²=7/4.

Candidate exhaustiveness and full isomorphisms are a separate remaining step.
"""
import sys,json,gzip,time,runpy,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
K=s.QQ.algebraic_field(s.I,s.sqrt(5),s.sqrt(7));ii=K.from_sympy(s.I);tk=K.from_sympy(K.ext.as_expr());tt=K.from_sympy(s.sqrt(7)/2);rr=K.from_sympy(3*s.I*s.sqrt(5)/5);dd=3*ii/2
assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(5)+s.sqrt(7)))==0
assert tt*tt==K.convert(s.Rational(7,4))and rr*rr==K.convert(s.Rational(-9,5))
powers={0:K.one};memo={}
def power(e):
 if e not in powers:powers[e]=tt**e
 return powers[e]
def poly(terms):
 key=tuple((int(e),str(c))for e,c in terms)
 if key not in memo:memo[key]=sum((K.convert(s.Rational(c))*power(e)for e,c in key),K.zero)
 return memo[key]
def eb(c):
 den=poly(c['den']);assert den;return(poly(c['real'])+ii*poly(c['imag']))/den
def ef4(c):
 a,b,c,d=map(eb,c);return a+rr*c # eta=0; all four denominators were checked.
def ef8(c):return ef4(c[:4])+dd*ef4(c[4:])
def nativepoly(p):return[(int(m[0]),str(c))for m,c in p.to_dict().items()]
def mapB(c):return eb({'real':nativepoly(c.real),'imag':nativepoly(c.imag),'den':nativepoly(c.den)})
def mapH(c):a,b=mapB(c.a),mapB(c.b);return a
def mapF(c):return mapH(c.a)+rr*mapH(c.b)
data=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));b=ef8(data['point_quadratic']['b']);c=ef8(data['point_quadratic']['c']);D=b*b-4*c;assert D
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
F=NativeQuadraticFunctionField(Adapter(),D)
def e16(c):return NativeQuadraticFraction(F,ef8(c[0]),ef8(c[1]))
points=[[e16(c)for c in row]for row in data['points']];wd=list(map(mapF,ns['descended']));relations=[[wd[16*i+j]for j in range(6)]for i in range(16)]
assert mapF(ns['mu'])==3*tt/20 and mapH(ns['S'])==rr*rr
f=mapF(ns['f']);assert f
assert points[:2]==[[F.zero,F.one,F(f*(-tt+dd)/2),F.zero],[F.zero,F.one,F(f*(-tt-dd)/2),F.zero]]
assert points[4]==[co.conjugate()for co in points[2]]and points[5]==[co.conjugate()for co in points[3]]
print('CLOSED_RAMIFICATION_ORIGINAL_W_AND_POINT_TABLE_SPECIALIZED_PASS','SECONDS',time.monotonic()-start,flush=True)
embedding=None
for n in range(7143,10000):
 prime=140*n+1
 if not s.isprime(prime):continue
 im=int(s.sqrt_mod(-1,prime,all_roots=True)[0]);m5=int(s.sqrt_mod(5,prime,all_roots=True)[0]);m7=int(s.sqrt_mod(7,prime,all_roots=True)[0]);theta=(im+m5+m7)%prime
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 try:
  value=sampleK(D);roots=s.sqrt_mod(value,prime,all_roots=True)
  if len(roots)!=2:continue
  tm=int(roots[0]);embedding=[prime,im,m5,m7,theta,tm]
  assert sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(theta,K.mod.degree()-j,prime)for j,a in enumerate(K.mod.to_list()))%prime==0
  for co in wd:sampleK(co)
  for row in points:
   for co in row:sampleK(co.a);sampleK(co.b)
 except (ZeroDivisionError,ValueError):continue
 break
assert embedding
def sample(co):return(sampleK(co.a)+tm*sampleK(co.b))%prime
for j in range(4):
 p=points[2+j];target=points[2+(j+1)%4];MM=[[sum((F(relations[4*i+l][k])*p[l]for l in range(4)),F.zero)for k in range(6)]for i in range(4)]
 assert all(not sum((target[i]*MM[i][k]for i in range(4)),F.zero)for k in range(6));E,rank=nmod_mat([[sample(co)for co in row]for row in MM],prime).rref();assert rank==3;cc=[next(k for k in range(6)if E[i,k])for i in range(3)];det=F.zero
 for perm in itertools.permutations(range(3)):
  term=F((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
  for a,b in enumerate(perm):term*=MM[a+1][cc[b]]
  det+=term
 assert det.norm();print('CLOSED_RAMIFICATION_ORIGINAL_POINT_EDGE_PASS',j,flush=True)
subsets={int(j):v for j,v in data['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in data['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
fil=certify(wd,F,sample,prime,spaces,points,table,int(data['full']),unit_callback=lambda nn:None);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(norms)
report={'status':'PASS','scope':'Original descended candidate at t=+sqrt7/2,eta0,r=3i sqrt5/5 has exact original4cycle/11ideal197normKoszulfiltration. Conjugation covers r/t/sign choices. Entirefiber candidatecover stillneedsproof.','field':'QQ(i,sqrt5,sqrt7)[theta]/auxquad, irreducibilitynotassumed','parameter':'t²=7/4','mu':'3t/20','r_square':'-9/5','auxiliary_square':str(K.to_sympy(D)),'filtration':fil,'verified_nonzero_K_norms':len(norms),'embedding_for_pivots_only':embedding,'elapsed_seconds':time.monotonic()-start}
Path('work/2403_binary_ramification_finite_flag.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS CLOSED_RAMIFIED_BINARY_CANDIDATE_FINITE_KOSZUL_FILTRATION',time.monotonic()-start,flush=True)
