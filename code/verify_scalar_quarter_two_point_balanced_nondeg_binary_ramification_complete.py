"""All AS4 objects on t²=7/4: six normalized tops, one class per sign."""
import sys,json,gzip,time,runpy,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1]
start=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False})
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
data=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));b=ef8(data['point_quadratic']['b']);c=ef8(data['point_quadratic']['c']);D=b*b-4*c;assert D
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

flag_report={'embedding_for_pivots_only':embedding,'filtration':fil,'verified_nonzero_K_norms':len(norms)}

# Exhaustiveness in the full original twelve-coordinate kernel.
from functools import lru_cache
parameter=ns['t'];T=K.convert(s.Rational(7,4));mu=3*tt/20
def param(expr):return sum((K.convert(c)*power(int(m[0]))for m,c in s.Poly(expr,parameter,domain=s.QQ).terms()),K.zero)
N=[[param(c)for c in row]for row in ns['N']];Fs={j:mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))for j in [0,4,7]};Gs={j:mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))for j in [3,5,6,10]};ff=mapF(ns['f']);gg=mapF(ns['g']);assert ff and gg
assert mu==mapF(ns['mu']);assert mapF(ns['lambdaF'])==17*tt/10
Ad=T*T-25*T+36;Bd=T*T-23*T+40;Cmu=(T-1)*(T*T-20*T+28);assert Ad==K.convert(s.Rational(-75,16))and Cmu==K.convert(s.Rational(-189,64))
assert T-2 and Ad and Cmu and T-4
assert (8*tt*Bd)**2-64*Ad*Cmu==K.zero
def add(a,b):
 out=dict(a)
 for m,c in b.items():
  cc=out.get(m,K.zero)+c
  if cc:out[m]=cc
  elif m in out:del out[m]
 return out
def scale(a,c):
 out={}
 for m,v in a.items():
  co=v*c
  if co:out[m]=co
 return out
def mul(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   m=tuple(x+y for x,y in zip(ma,mb));cc=out.get(m,K.zero)+ca*cb
   if cc:out[m]=cc
   elif m in out:del out[m]
 return out
def matrix(values):
 C=[[{}for j in range(12)]for i in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):
  q={}
  for k,c in enumerate(row):
   if c:q=add(q,scale(values[k],c))
  C[i][j]=q;C[j][i]=scale(q,-K.one)
 return C
def pff(C,dim):
 zero=(0,)*dim
 @lru_cache(None)
 def pf(ix):
  if not ix:return{zero:K.one}
  if len(ix)==2:return C[ix[0]][ix[1]]
  out={}
  for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),K.convert(-1 if j%2==0 else 1)))
  return out
 return pf
data=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz').read_bytes()));sy=data['quartic_syzygies'];aw=data['A_witness'];need=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz').read_bytes()));bw=need['boundary_witness']
remaining=[0,3,4,5,6,7,10,11];loc={j:i for i,j in enumerate(remaining)};zero=(0,)*8
def var(j):return{tuple(int(k==loc[j])for k in range(8)):K.one}
values={j:var(j)for j in remaining};Bv={1:(K.one-rr)/4,2:17*tt/10,8:(K.one+3*rr)/8,9:mu};values.update({j:{zero:c}for j,c in Bv.items()});pf=pff(matrix(values),8);P=pf(tuple(range(6)));original=[scale(pf(tuple(ix)),K.one/K.convert(s.Rational(c)))for ix,c in zip(sy['original_indices'],sy['normalizing_constants'])];lookup={tuple(ix):j for j,ix in enumerate(sy['original_indices'])}
sources=[]
for identity in sy['syzygies']:
 q={}
 for j,coeff in identity:q=add(q,scale(original[j],sum((K.convert(s.Rational(c))*power(e)for e,c in enumerate(coeff)),K.zero)))
 assert all(sum(m)<=3 for m in q);sources.append(q)
ww=[]
for identity in bw['identities']:
 row={}
 for j,c in identity:
  ix,e=bw['source_metadata'][j];k=lookup[tuple(ix)];row[k]=row.get(k,K.zero)+K.convert(s.Rational(c))*power(e)
 ww.append(row)
g=(T-4)*(625*T*T-3074*T+7921);assert g
for h,i in enumerate([0,4,7]):
 target=mul(P,add(var(i),scale(var(11),-Fs[i])));sub={}
 for j in set(ww[h])|set(ww[3]):sub=add(sub,scale(original[j],ww[h].get(j,K.zero)-Fs[i]*ww[3].get(j,K.zero)))
 residual=add(target,scale(sub,-K.one));assert all(sum(m)<=3 for m in residual);coeff={}
 for j,e,c in aw['identities'][h]:
  k,b=divmod(j,4)
  if b in [1,3]:continue
  value=K.convert(s.Rational(c))*power(e)*(K.one if b==0 else rr);coeff[k]=coeff.get(k,K.zero)+value
 answer={}
 for k,c in coeff.items():answer=add(answer,scale(sources[k],c))
 assert answer==scale(residual,g),('OriginalClosedALinearIdentity',h)
 print('CLOSED_RAMIFICATION_ORIGINAL_P_A_LINEAR_NECESSITY_PASS',h,'SECONDS',time.monotonic()-start,flush=True)
MM=[[param(c)for c in row]for row in ns['M']];AA=[0,4,7,11];DD=[3,5,6,10];BC=[1,2,8,9];fv=[Fs[0],Fs[4],Fs[7],K.one];fbar=[mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]).conjugate())for j in [0,4,7]]+[K.one]
for row,co in zip(AA,fbar):assert -sum((MM[row][j]*Gs[j]for j in DD),K.zero)==gg*co
assert gg**3==ff*mapF(ns['f'].conjugate());jB={i:-sum((MM[i][j]*Bv[j]for j in BC),K.zero)for i in BC};assert 3*jB[1]+2*jB[8]==K.one and jB[9]==mu and -jB[1]+2*jB[8]==-rr
print('CLOSED_RAMIFICATION_ORIGINAL_J_FORCES_D_LINEARS_PASS',flush=True)
zz=(0,0);values={j:{zz:c}for j,c in Bv.items()};values.update({j:{(1,0):c}for j,c in Fs.items()});values[11]={(1,0):K.one};values.update({j:{(0,1):c}for j,c in Gs.items()});pf2=pff(matrix(values),2);P2=pf2(tuple(range(6)));targets=[mul(P2,{(1,1):K.one,zz:-K.one}),mul(P2,{(3,0):K.one,zz:-ff})];degree=max(sum(m)for q in targets for m in q);sources=[]
for ix in itertools.combinations(range(12),8):
 q=pf2(ix)
 if not q:continue
 deg=max(map(sum,q));char=next(iter((a+2*b)%3 for a,b in q));assert all((a+2*b)%3==char for a,b in q)
 for a in range(degree-deg+1):
  for b in range(degree-deg-a+1):
   if(char+a+2*b)%3==0:sources.append({(i+a,j+b):c for(i,j),c in q.items()})
mons=sorted({m for q in sources+targets for m in q});functional={}
for a,b in mons:assert(a-b)%3==0;functional[(a,b)]=ff**((a-b)//3)
for j,q in enumerate(sources+targets):assert not sum((c*functional[m]for m,c in q.items()),K.zero),('ClosedExactPhi',j)
assert all((a-b)%3==0 for a,b in P2)
assert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),K.zero)
flag=flag_report;prime,im,m5,m7,theta,tm=flag['embedding_for_pivots_only']
def sample(co):
 out=0
 for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
 return out
_,rank=nmod_mat([[sample(q.get(m,K.zero))for m in mons]for q in sources],prime).rref();assert rank==len(mons)-1
print('CLOSED_RAMIFICATION_EXACT_RESIDUAL_RANK_PASS',rank,'MONOMS',len(mons),flush=True)

seed_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_ramification_seed.json';seed=json.loads(seed_path.read_text());seedv=[K.from_sympy(s.sympify(c))for c in seed['v']];z=seedv[11];assert z**3==ff
expected=[K.zero]*12
for j,c in Bv.items():expected[j]=c
for j,c in Fs.items():expected[j]=z*c
for j,c in Gs.items():expected[j]=c/z
expected[11]=z;assert seedv==expected and 3*seedv[1]+2*seedv[8]==K.one
CC=[[K.zero]*12 for j in range(12)]
for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((c*v for c,v in zip(row,seedv)),K.zero);CC[j][i]=-CC[i][j]
@lru_cache(None)
def seedpf(ix):
 if not ix:return K.one
 return sum((CC[ix[0]][ix[j]]*seedpf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),K.zero)
seedP=seedpf(tuple(range(6)));assert seedP
for i,j in itertools.combinations(range(6,12),2):assert not seedpf(tuple(range(6))+(i,j))
print('EXPLICIT_CLOSED_RAMIFICATION_REPRESENTATIVE_ALL_ORIGINAL_BORDER_PFAFFIANS_PASS',flush=True)
frameK=[]
for row in ns['frame'].tolist():
 out=[]
 for j,co in enumerate(row):
  if co:out.append((j,sum((K.from_sympy(c)*power(int(m[0]))for m,c in s.Poly(co,parameter,domain=s.QQ_I).terms()),K.zero)))
 frameK.append(out)
weights=[0,-1,2,1]
for row in range(16):
 for col in range(16):
  ww=sum((a*CC[i][j]*b for i,a in frameK[row]for j,b in frameK[col]),K.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);assert wd[16*row+col]==ww*z**exponent
print('EXPLICIT_RAMIFICATION_ALL256_GL_DESCENT_TO_VERIFIED_KOSZUL_TENSOR_PASS',flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_ramification_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
report={'status':'PASS','scope':'ENTIRE closed binary projection t²=7/4, scalar Nakayama +/-i: exactly SIX normalized rank6 cyclic candidates, ONE AS4 isomorphism class per sign, full graded Aut Gm. tflip identifies +/-sqrt7/2. Not global classification.',
'parameter':'t=+sqrt7/2; opposite t by exact full tflip','original_all_parameter_kernel_dependency':'Fresh generic family verifier reconstructs full polynomial kernel/cyclic constraints, all parameter frame covariance',
'necessary_B_dependency_sha256':hashlib.sha256(necessary_path.read_bytes()).hexdigest(),'original_closed_A_necessary_identities':3,'A_multiplier':'(t²-4)*(625t⁴-3074t²+7921), explicitly nonzero','D_linears_by_original_J':True,'mu':'3t/20','r_square':'-9/5','two_variable_exact_functional':True,'two_variable_fixed_matrix_rank':rank,'two_variable_monomials':len(mons),'original_SS_P_nonzero':True,'normalized_closed_candidates':6,
'filtration':flag_report['filtration'],'verified_nonzero_K_pivot_norms':197,'closed_field':'QQ(i,sqrt5,sqrt7),theta0=i+sqrt5+sqrt7; auxiliary quadratic etale algebra, irreducibility not assumed','auxiliary_square':str(K.to_sympy(D)),
'AS_recognition':'For scalar-cyclic quartic W its full contraction annihilator is two-sided and yields finite Frobenius apolar E14641. The exact 11-ideal Koszul filtration proves E Koszul, hence QUADRATIC. Therefore E=A! from the original degree2 contraction kernel, and Koszul-Frobenius duality gives original A AS4/HS4. No inference from finite Hilbert agreement.',
'full_isomorphisms':'Full fixed nondegenerate binary normalizer modulo scalars is S3; exact original mu3/J actions preserve this fiber and act freely on the six points (r nonzero, Z³=f nonzero). Thus one class and gradedAutGm. Opposite t is full-frame tflip. Top tensor recovered from quadratic dual E4 line.',
'embedding_for_pivot_choices_only':flag_report['embedding_for_pivots_only'],'input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},
'explicit_seed':str(seed_path.relative_to(ROOT)),'explicit_seed_sha256':hashlib.sha256(seed_path.read_bytes()).hexdigest(),'explicit_seed_original_SS_P':str(s.simplify(s.expand(K.to_sympy(seedP)))),'explicit_seed_original_border_pfaffians':15,
'explicit_seed_original_GL_descent_coefficients':256,
'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Other exceptional binary parameters remain open.','General xa²+yac corrections, other global strata/coverage/audits remain open.','Only graded automorphism groups; ordinary isomorphism existence via Bell-Zhang does not assert all maps graded.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_BINARY_RAMIFICATION_ONE_AS4_CLASS_FULL_GRADED_AUT_Gm',time.monotonic()-start,flush=True)
