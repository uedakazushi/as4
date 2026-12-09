"""Complete closed binary t²=2 fiber: fourteen tops, twelve AS4 candidates, two AS4 classes."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1]
from scalar_quarter_binary_T2_necessities import verify as verify_T2_necessities
start=time.monotonic();exception_report=verify_T2_necessities(ROOT);ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False})
K=s.QQ.algebraic_field(s.I,s.sqrt(2));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2));delta=K.from_sympy(s.I*s.sqrt(2));assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)))==0
point_input=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));memo={};powers={0:K.one}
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
 bb=e8(point_input['point_quadratic']['b']);cc=e8(point_input['point_quadratic']['c']);D=bb*bb-4*cc;assert D and D.norm();F=NativeQuadraticFunctionField(Fr,D)
 def lift(co):return NativeQuadraticFraction(F,co,Fr.zero)
 def e16(co):return NativeQuadraticFraction(F,e8(co[0]),e8(co[1]))
 points=[[e16(co)for co in row]for row in point_input['points']];wd0=list(map(mapF,ns['descended']));wd=list(map(lift,wd0));f=mapF(ns['f']);assert f.norm()and mapF(ns['mu'])==Fr(mu)and mapH(ns['S'])==S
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
 subsets={int(j):v for j,v in point_input['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in point_input['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
 def unit(nn):assert nn.norm(), 'All conjugates of inverse determinant nonzero'
 fil=certify(wd,F,sample,prime,spaces,points,table,int(point_input['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn.norm()for nn in norms)
 mu=Fr(mu);E=Fr;E.convert=lambda v:E(K.convert(v))
 from functools import lru_cache
 parameter=ns['t'];T=E.convert(2)
 def param(expr):return sum((E.convert(c)*power(int(m[0]))for m,c in s.Poly(expr,parameter,domain=s.QQ).terms()),E.zero)
 N=[[param(c)for c in row]for row in ns['N']];Fs={j:mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))for j in [0,4,7]};Gs={j:mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))for j in [3,5,6,10]};ff=mapF(ns['f']);gg=mapF(ns['g']);assert ff and gg
 assert mu==mapF(ns['mu']);lam=mapF(ns['lambdaF']);assert lam==4*mu+tt
 Ad=T*T-25*T+36;Bd=T*T-23*T+40;Cmu=(T-1)*(T*T-20*T+28);assert Ad==E.convert(-10)and Cmu==E.convert(-8)
 assert Ad and Cmu and T-4
 assert (8*tt*Bd)**2-64*Ad*Cmu==E.convert(-4608)
 def add(a,b):
  out=dict(a)
  for m,c in b.items():
   cc=out.get(m,E.zero)+c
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
    m=tuple(x+y for x,y in zip(ma,mb));cc=out.get(m,E.zero)+ca*cb
    if cc:out[m]=cc
    elif m in out:del out[m]
  return out
 def matrix(values):
  C=[[{}for j in range(12)]for i in range(12)]
  for row,(i,j)in zip(N,ns['PAIRS']):
   q={}
   for k,c in enumerate(row):
    if c:q=add(q,scale(values[k],c))
   C[i][j]=q;C[j][i]=scale(q,-E.one)
  return C
 def pff(C,dim):
  zero=(0,)*dim
  @lru_cache(None)
  def pf(ix):
   if not ix:return{zero:E.one}
   if len(ix)==2:return C[ix[0]][ix[1]]
   out={}
   for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),E.convert(-1 if j%2==0 else 1)))
   return out
  return pf
 data=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz').read_bytes()));sy=data['quartic_syzygies'];aw=data['A_witness'];need=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz').read_bytes()));bw=need['boundary_witness']
 remaining=[0,3,4,5,6,7,10,11];loc={j:i for i,j in enumerate(remaining)};zero=(0,)*8
 def var(j):return{tuple(int(k==loc[j])for k in range(8)):E.one}
 values={j:var(j)for j in remaining};Bv={1:(E.one-rr)/4,2:lam,8:(E.one+3*rr)/8,9:mu};values.update({j:{zero:c}for j,c in Bv.items()});pf=pff(matrix(values),8);P=pf(tuple(range(6)));original=[scale(pf(tuple(ix)),E.one/E.convert(s.Rational(c)))for ix,c in zip(sy['original_indices'],sy['normalizing_constants'])];lookup={tuple(ix):j for j,ix in enumerate(sy['original_indices'])}
 sources=[]
 for identity in sy['syzygies']:
  q={}
  for j,coeff in identity:q=add(q,scale(original[j],sum((E.convert(s.Rational(c))*power(e)for e,c in enumerate(coeff)),E.zero)))
  assert all(sum(m)<=3 for m in q);sources.append(q)
 ww=[]
 for identity in bw['identities']:
  row={}
  for j,c in identity:
   ix,e=bw['source_metadata'][j];k=lookup[tuple(ix)];row[k]=row.get(k,E.zero)+E.convert(s.Rational(c))*power(e)
  ww.append(row)
 g=(T-4)*(625*T*T-3074*T+7921);assert g
 xi=[E.one,E(eta),rr,E(eta)*rr]
 for h,i in enumerate([0,4,7]):
  target=mul(P,add(var(i),scale(var(11),-Fs[i])));sub={}
  for j in set(ww[h])|set(ww[3]):sub=add(sub,scale(original[j],ww[h].get(j,E.zero)-Fs[i]*ww[3].get(j,E.zero)))
  residual=add(target,scale(sub,-E.one));assert all(sum(m)<=3 for m in residual);coeff={}
  for j,e,c in aw['identities'][h]:
   k,b=divmod(j,4)
   value=E.convert(s.Rational(c))*power(e)*xi[b];coeff[k]=coeff.get(k,E.zero)+value
  answer={}
  for k,c in coeff.items():answer=add(answer,scale(sources[k],c))
  assert answer==scale(residual,g),('OriginalClosedALinearIdentity',h)
  print('CLOSED_T2_OLD_B_ORIGINAL_P_A_LINEAR_NECESSITY_PASS',h,'SECONDS',time.monotonic()-start,flush=True)
 MM=[[param(c)for c in row]for row in ns['M']];AA=[0,4,7,11];DD=[3,5,6,10];BC=[1,2,8,9];fv=[Fs[0],Fs[4],Fs[7],E.one];fbar=[mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]).conjugate())for j in [0,4,7]]+[E.one]
 for row,co in zip(AA,fbar):assert -sum((MM[row][j]*Gs[j]for j in DD),E.zero)==gg*co
 assert gg**3==ff*mapF(ns['f'].conjugate());jB={i:-sum((MM[i][j]*Bv[j]for j in BC),E.zero)for i in BC};assert 3*jB[1]+2*jB[8]==E.one and jB[9]==mu and -jB[1]+2*jB[8]==-rr
 print('CLOSED_T2_OLD_B_ORIGINAL_J_FORCES_D_LINEARS_PASS',flush=True)
 zz=(0,0);values={j:{zz:c}for j,c in Bv.items()};values.update({j:{(1,0):c}for j,c in Fs.items()});values[11]={(1,0):E.one};values.update({j:{(0,1):c}for j,c in Gs.items()});pf2=pff(matrix(values),2);P2=pf2(tuple(range(6)));targets=[mul(P2,{(1,1):E.one,zz:-E.one}),mul(P2,{(3,0):E.one,zz:-ff})];degree=max(sum(m)for q in targets for m in q);sources=[]
 for ix in itertools.combinations(range(12),8):
  q=pf2(ix)
  if not q:continue
  deg=max(map(sum,q));char=next(iter((a+2*b)%3 for a,b in q));assert all((a+2*b)%3==char for a,b in q)
  for a in range(degree-deg+1):
   for b in range(degree-deg-a+1):
    if(char+a+2*b)%3==0:sources.append({(i+a,j+b):c for(i,j),c in q.items()})
 mons=sorted({m for q in sources+targets for m in q});functional={}
 for a,b in mons:assert(a-b)%3==0;functional[(a,b)]=ff**((a-b)//3)
 for j,q in enumerate(sources+targets):assert not sum((c*functional[m]for m,c in q.items()),E.zero),('ClosedExactPhi',j)
 assert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),E.zero)
 prime,im,tp,theta,rm,tm=embedding
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sample(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
 _,rank=nmod_mat([[sample(q.get(m,E.zero))for m in mons]for q in sources],prime).rref();assert rank==len(mons)-1
 print('CLOSED_T2_OLD_B_EXACT_RESIDUAL_RANK_PASS',rank,'MONOMS',len(mons),flush=True)


 # Work over the full cubic etale algebra Z³=f; each geometric root is covered.
 CubicAlgebra=ns['CubicAlgebra'];KA=CubicAlgebra(Fr,ff);z=KA.generator;zinv=(z**2)*KA(Fr.one/ff);assert z*zinv==KA.one
 seedv=[KA.zero]*12
 for j,c in Bv.items():seedv[j]=KA(c)
 for j,c in Fs.items():seedv[j]=z*KA(c)
 for j,c in Gs.items():seedv[j]=zinv*KA(c)
 seedv[11]=z;assert 3*seedv[1]+2*seedv[8]==KA.one
 CC=[[KA.zero]*12 for j in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((KA(c)*v for c,v in zip(row,seedv)),KA.zero);CC[j][i]=-CC[i][j]
 @lru_cache(None)
 def seedpf(ix):
  if not ix:return KA.one
  return sum((CC[ix[0]][ix[j]]*seedpf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),KA.zero)
 seedP=seedpf(tuple(range(6)));assert seedP
 # The norm of multiplication by P in the cubic algebra certifies every Z-root.
 Pmat=[]
 for e in range(3):Pmat.append((seedP*(z**e)).co)
 pdet=Fr.zero
 for perm in itertools.permutations(range(3)):
  term=Fr((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
  for a,b in enumerate(perm):term*=Pmat[a][b]
  pdet+=term
 assert pdet.norm()
 for i,j in itertools.combinations(range(6,12),2):assert not seedpf(tuple(range(6))+(i,j))
 frameK=[]
 for row in ns['frame'].tolist():
  entries=[]
  for j,co in enumerate(row):
   if co:entries.append((j,sum((Fr(K.from_sympy(c))*power(int(m[0]))for m,c in s.Poly(co,parameter,domain=s.QQ_I).terms()),Fr.zero)))
  frameK.append(entries)
 weights=[0,-1,2,1]
 for row in range(16):
  for col in range(16):
   ww=sum((KA(a)*CC[i][j]*KA(b)for i,a in frameK[row]for j,b in frameK[col]),KA.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);factor=z**exponent if exponent>=0 else zinv**(-exponent);assert KA(wd0[16*row+col])==ww*factor
 print('T2_ALL_CUBIC_SEEDS_ORIGINAL_15_PFAFFIANS_P_UNIT_ALL256_GL_PASS',label,flush=True)
 results.append({'case':label,'status':'PASS','eta_sign':sign,'r_square':'(1+18sign*i)/25','elliptic_Y':'2i'if sign==1 else'-2i','old_B_normalized_candidates':6,'finite_filtration':fil,'original_nonzero_pivot_norms':197,'original_A_identities':3,'D_by_full_J':True,'residual_rank':rank,'original_cubic_seed_border_Pfaffians':15,'original_cubic_seed_GL_coefficients':256,'cubic_P_unit_all_roots':True,'embedding_for_pivots_only':embedding})
 print('PASS T2_COMPLETE_OLD_B_CASE',label,'SECONDS',time.monotonic()-start,flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_exception_T2_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2
report={'status':'PASS','scope':'ENTIRE closed binary t²=2 rank6 P-unit scalar-cyclic candidates: fourteen normalized tops, twelve AS4/HS4 and two extra tops with exact A4=37. Exactly TWO full AS4 isomorphism classes per Nakayama sign, full gradedAutGm. Not global classification.','parameter':'t=+sqrt2; -sqrt2 by full tflip','normalized_rank6_candidates':14,'normalized_AS4_candidates':12,'nonAS_candidates':2,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','full_elliptic_invariants':['(2,2i)','(2,-2i)'],'exceptional_necessities_and_growth':exception_report,'old_B_cases':results,'AS_recognition':'Actual scalar-cyclic apolar finite Koszul filtration => apolar E quadratic=A!, hence original A AS4/HS4. No finite-Hilbert shortcut.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_exception_T2_witnesses.json.gz']},'limitations':['Other exceptional closed binary fibers and general xa²+yac corrections remain open.','Other strata/global coverage/independent audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_T2_FOURTEEN_TOPS_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
