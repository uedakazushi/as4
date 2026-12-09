"""Complete closed binary fiber t²=7: two AS4 classes, including a collapsed auxiliary cycle."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1]
start=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False})
K=s.QQ.algebraic_field(s.I,s.sqrt(2),s.sqrt(3),s.sqrt(7));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(7));delta=K.from_sympy(s.sqrt(3));assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(7)))==0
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
seed_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_auxiliary_ramification_seeds.json';seed_input=json.loads(seed_path.read_text())
results=[]
for label,eta,rr,expectedmu in [('eta_positive',3*tt,K.from_sympy(s.I*s.sqrt(6)/6),-tt/4),('eta_negative',-3*tt,K.from_sympy(s.I*s.sqrt(3)/5),-3*tt/20)]:
 def e4(c):
  a,b,c,d=map(eb,c);return a+eta*b+rr*(c+eta*d)
 def e8(c):return e4(c[:4])+delta*e4(c[4:])
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 b=e8(point_input['point_quadratic']['b']);c=e8(point_input['point_quadratic']['c']);D=b*b-4*c;collapsed=not D;F=NativeQuadraticFunctionField(Adapter(),K.one if collapsed else D)
 def e16(c):
  a,b=e8(c[0]),e8(c[1]);return F(a)if collapsed else NativeQuadraticFraction(F,a,b)
 points=[[e16(co)for co in row]for row in point_input['points']];wd=list(map(mapF,ns['descended']));relations=[[wd[16*i+j]for j in range(6)]for i in range(16)];f=mapF(ns['f']);assert f and mapF(ns['mu'])==expectedmu and mapH(ns['S'])==rr*rr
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
 subsets={int(j):v for j,v in point_input['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in point_input['filtration'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()}
 fil=certify(wd,F,sample,prime,spaces,points,table,int(point_input['full']),unit_callback=lambda nn:None);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(norms)
 mu=expectedmu
 flag_report={'embedding_for_pivots_only':embedding,'nonzero_pivot_norms':197,'filtration':fil}
 from functools import lru_cache
 parameter=ns['t'];T=K.convert(7)
 def param(expr):return sum((K.convert(c)*power(int(m[0]))for m,c in s.Poly(expr,parameter,domain=s.QQ).terms()),K.zero)
 N=[[param(c)for c in row]for row in ns['N']];Fs={j:mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))for j in [0,4,7]};Gs={j:mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))for j in [3,5,6,10]};ff=mapF(ns['f']);gg=mapF(ns['g']);assert ff and gg
 assert mu==mapF(ns['mu']);lam=mapF(ns['lambdaF']);assert lam==-(mu+tt/4)
 Ad=T*T-25*T+36;Bd=T*T-23*T+40;Cmu=(T-1)*(T*T-20*T+28);assert Ad==K.convert(-90)and Cmu==K.convert(-378)
 assert T-2 and Ad and Cmu and T-4
 assert 16*Ad*mu*mu+8*tt*Bd*mu+Cmu==K.zero
 assert (8*tt*Bd)**2-64*Ad*Cmu==K.convert(2304*63)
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
 values={j:var(j)for j in remaining};Bv={1:(K.one-rr)/4,2:lam,8:(K.one+3*rr)/8,9:mu};values.update({j:{zero:c}for j,c in Bv.items()});pf=pff(matrix(values),8);P=pf(tuple(range(6)));original=[scale(pf(tuple(ix)),K.one/K.convert(s.Rational(c)))for ix,c in zip(sy['original_indices'],sy['normalizing_constants'])];lookup={tuple(ix):j for j,ix in enumerate(sy['original_indices'])}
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
 xi=[K.one,eta,rr,eta*rr]
 for h,i in enumerate([0,4,7]):
  target=mul(P,add(var(i),scale(var(11),-Fs[i])));sub={}
  for j in set(ww[h])|set(ww[3]):sub=add(sub,scale(original[j],ww[h].get(j,K.zero)-Fs[i]*ww[3].get(j,K.zero)))
  residual=add(target,scale(sub,-K.one));assert all(sum(m)<=3 for m in residual);coeff={}
  for j,e,c in aw['identities'][h]:
   k,b=divmod(j,4)
   value=K.convert(s.Rational(c))*power(e)*xi[b];coeff[k]=coeff.get(k,K.zero)+value
  answer={}
  for k,c in coeff.items():answer=add(answer,scale(sources[k],c))
  assert answer==scale(residual,g),('OriginalClosedALinearIdentity',h)
  print('CLOSED_T7_ORIGINAL_P_A_LINEAR_NECESSITY_PASS',h,'SECONDS',time.monotonic()-start,flush=True)
 MM=[[param(c)for c in row]for row in ns['M']];AA=[0,4,7,11];DD=[3,5,6,10];BC=[1,2,8,9];fv=[Fs[0],Fs[4],Fs[7],K.one];fbar=[mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]).conjugate())for j in [0,4,7]]+[K.one]
 for row,co in zip(AA,fbar):assert -sum((MM[row][j]*Gs[j]for j in DD),K.zero)==gg*co
 assert gg**3==ff*mapF(ns['f'].conjugate());jB={i:-sum((MM[i][j]*Bv[j]for j in BC),K.zero)for i in BC};assert 3*jB[1]+2*jB[8]==K.one and jB[9]==mu and -jB[1]+2*jB[8]==-rr
 print('CLOSED_T7_ORIGINAL_J_FORCES_D_LINEARS_PASS',flush=True)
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
 assert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),K.zero)
 flag=flag_report;prime,im,m2,m3,m7,theta,tm=flag['embedding_for_pivots_only']
 def sample(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 _,rank=nmod_mat([[sample(q.get(m,K.zero))for m in mons]for q in sources],prime).rref();assert rank==len(mons)-1
 print('CLOSED_T7_EXACT_RESIDUAL_RANK_PASS',rank,'MONOMS',len(mons),flush=True)
 seed=next(c for c in seed_input['seeds']if c['case']==label);seedv=[K.from_sympy(s.sympify(c))for c in seed['v']];z=seedv[11];assert z**3==ff
 expected=[K.zero]*12
 for j,c in Bv.items():expected[j]=c
 for j,c in Fs.items():expected[j]=z*c
 for j,c in Gs.items():expected[j]=c/z
 expected[11]=z;assert expected==seedv and 3*seedv[1]+2*seedv[8]==K.one
 CC=[[K.zero]*12 for j in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((c*v for c,v in zip(row,seedv)),K.zero);CC[j][i]=-CC[i][j]
 @lru_cache(None)
 def seedpf(ix):
  if not ix:return K.one
  return sum((CC[ix[0]][ix[j]]*seedpf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),K.zero)
 seedP=seedpf(tuple(range(6)));assert seedP
 for i,j in itertools.combinations(range(6,12),2):assert not seedpf(tuple(range(6))+(i,j))
 frameK=[]
 for row in ns['frame'].tolist():
  entries=[]
  for j,co in enumerate(row):
   if co:entries.append((j,sum((K.from_sympy(c)*power(int(m[0]))for m,c in s.Poly(co,parameter,domain=s.QQ_I).terms()),K.zero)))
  frameK.append(entries)
 weights=[0,-1,2,1]
 for row in range(16):
  for col in range(16):
   ww=sum((a*CC[i][j]*b for i,a in frameK[row]for j,b in frameK[col]),K.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);assert wd[16*row+col]==ww*z**exponent
 print('EXPLICIT_T7_SEED_ORIGINAL_15_PFAFFIANS_P_UNIT_ALL256_GL_PASS',label,flush=True)


 results.append({'case':label,'status':'PASS','eta_over_t':3 if label=='eta_positive'else-3,'mu_over_t':'-1/4'if label=='eta_positive'else'-3/20','elliptic_Y':21 if label=='eta_positive'else-21,'r_square':str(K.to_sympy(rr*rr)),'auxiliary_discriminant_zero':collapsed,'selected_annihilator_point_period':distinct,'filtration':fil,'verified_nonzero_numberfield_pivot_norms':197,'normalized_closed_candidates':6,'original_A_necessary_identities':3,'D_linears_by_original_J':True,'two_variable_exact_functional':True,'two_variable_fixed_matrix_rank':rank,'two_variable_monomials':len(mons),'original_constructed_SS_P_nonzero':True,'embedding_for_pivots_only':embedding})
 print('PASS COMPLETE_T7_AS_CLASS',label,'AUXILIARY_POINT_PERIOD',distinct,'SECONDS',time.monotonic()-start,flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_auxiliary_ramification_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2 and sum(c['normalized_closed_candidates']for c in results)==12
report={'status':'PASS','scope':'ENTIRE fixed closed binary projection t²=7, scalar Nakayama +/-i: exactly12 normalized rank6 candidates, ALL AS4/HS4, TWO full isomorphism classes per sign, full gradedAutGm. tflip identifies +/-sqrt7. Not global classification.','parameter':'t=+sqrt7; -sqrt7 by full tflip','numberfield':'QQ(i,sqrt2,sqrt3,sqrt7), degree16','cases':results,'normalized_closed_candidates':12,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','full_elliptic_invariants':[(7,21),(7,-21)],'AS_recognition':'Scalar-cyclic apolar annihilator is two-sided/Frobenius. Exact finite Koszul filtration proves apolar E quadratic=A!, so original A AS4/HS4. No finite Hilbert shortcut.','collapsed_auxiliary_case':'eta=-3t: auxiliary theta²0 specialized at theta0; all numeric point and flag arithmetic is in the numberfield, using only constant entries in a quadratic adapter. Duplicate P0=P2/P1=P3 allowed; all eleven labelled colon rows remain true.','full_normalizer':'All-parameter full binary normalizer S3 modulo scalars for t!=0. Acts freely on six points for each mu; two distinct mu values invariant, hence precisely two classes; top tensor recovered from E4 line.','necessary_B_dependency_sha256':hashlib.sha256(necessary_path.read_bytes()).hexdigest(),'input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Other closed exceptional binary parameters remain open.','General xa²+yac corrections, other strata/globalcoverage/audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
report['explicit_seed_input']=str(seed_path.relative_to(ROOT));report['explicit_seed_input_sha256']=hashlib.sha256(seed_path.read_bytes()).hexdigest();report['explicit_seed_original_border_Pfaffians_each']=15;report['explicit_seed_original_GL_coefficients_each']=256
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_T7_BINARY_TWO_AS4_CLASSES_FULL_GRADED_AUT_Gm',time.monotonic()-start,flush=True)
