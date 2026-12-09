"""Exhaustiveness over the generic binary projection, with original identities.

No assertion about all closed t, the x/y correction, or global coverage.
"""
import sys,json,gzip,time,hashlib,runpy,itertools
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from scalar_quarter_native_pfaffians import native_pfaffians
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic()
necessity=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_necessity.py'),init_globals={'AS4_WRITE_CERTIFICATE':False})
family=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False})
for name in ['t','B','H','F','mu','muH','r','lambdaF','N','PAIRS','function','old','new','f','M','g','S']:
 globals()[name]=family[name]
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_generic_complete';ip=ROOT/'research_inputs'/(SLUG+'.json.gz');data=json.loads(gzip.decompress(ip.read_bytes()))
sy=data['quartic_syzygies'];bw=necessity['data']['boundary_witness'];remaining=[0,3,4,5,6,7,10,11];loc={j:i for i,j in enumerate(remaining)};zero=(0,)*8
def add(a,b):
 out=dict(a)
 for mon,c in b.items():
  co=out.get(mon,F.zero)+c
  if co:out[mon]=co
  elif mon in out:del out[mon]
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
   mon=tuple(x+y for x,y in zip(ma,mb));co=out.get(mon,F.zero)+ca*cb
   if co:out[mon]=co
   elif mon in out:del out[mon]
 return out
def pfaffians(C,nvars):
 zz=(0,)*nvars
 @lru_cache(None)
 def pf(ix):
  if not ix:return{zz:F.one}
  if len(ix)==2:return C[ix[0]][ix[1]]
  out={}
  for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),F(-1 if j%2==0 else 1)))
  return out
 return pf
def matrix(values):
 C=[[{}for j in range(12)]for i in range(12)]
 for row,(i,j)in zip(N,PAIRS):
  out={}
  for k,co in enumerate(row):
   if co:out=add(out,scale(values[k],F(B(co))))
  C[i][j]=out;C[j][i]=scale(out,-F.one)
 return C
values={j:{tuple(int(k==loc[j])for k in range(8)):F.one}for j in remaining}
values.update({1:{zero:(F.one-r)/4},2:{zero:lambdaF},8:{zero:(F.one+3*r)/8},9:{zero:mu}})
pf=pfaffians(matrix(values),8);P=pf(tuple(range(6)))
raw=[pf(tuple(ix))for ix in sy['original_indices']]
normalized=[scale(q,F(B(1/s.Rational(c))))for q,c in zip(raw,sy['normalizing_constants'])]
low=[{m:c for m,c in q.items()if sum(m)<4}for q in normalized]
native=native_pfaffians(s.Matrix(N)[:,remaining],(t,),());cx=native['context'];gg=cx.gens()
base=[native['pfaffian'](tuple(ix))/fmpq(c)for ix,c in zip(sy['original_indices'],sy['normalizing_constants'])];lookup={tuple(ix):j for j,ix in enumerate(sy['original_indices'])}
for k,identity in enumerate(sy['syzygies']):
 total=cx.constant(0)
 for j,coeff in identity:total+=base[j]*sum((gg[8]**e*fmpq(c)for e,c in enumerate(coeff)),cx.constant(0))
 assert not total,k
for k,identity in enumerate(bw['identities']):
 total=cx.constant(0)
 for j,c in identity:
  ix,power=bw['source_metadata'][j];total+=base[lookup[tuple(ix)]]*gg[8]**power*fmpq(c)
 assert total==native['SS']*gg[[0,2,5,7][k]],k
for q,q0 in zip(normalized,base):
 expected={}
 for mon,c in q0.to_dict().items():expected.setdefault(mon[:8],{})[(mon[8],)]=c
 highest={m:c for m,c in q.items()if sum(m)==4};assert set(highest)==set(expected)
 for m,c in highest.items():
  assert not c.b and not c.a.b and not c.a.a.imag
  assert c.a.a.real==B.context.from_dict(expected[m])*c.a.a.den
print('ORIGINAL_FILTERED_REDUCTION_ALL_DEPENDENCIES_PASS','SECONDS',time.monotonic()-start,flush=True)
def pc(coeff):return F(B(sum(s.Rational(c)*t**e for e,c in enumerate(coeff))))
sources=[]
for identity in sy['syzygies']:
 q={}
 for j,coeff in identity:q=add(q,scale(low[j],pc(coeff)))
 assert all(sum(m)<=3 for m in q);sources.append(q)
ww=[]
for identity in bw['identities']:
 out={}
 for j,c in identity:
  ix,power=bw['source_metadata'][j];k=lookup[tuple(ix)];out[k]=out.get(k,F.zero)+F(B(s.Rational(c)*t**power))
 ww.append(out)
lowcomb=[]
for identity in ww:
 q={}
 for j,c in identity.items():q=add(q,scale(low[j],c))
 lowcomb.append(q)
Fs={j:function('v'+str(j),old['v'+str(j)])for j in [0,4,7]};Gs={j:function('v'+str(j)+'Z',new['v'+str(j)+'Z'])for j in [3,5,6,10]}
def var(j):return{tuple(int(k==loc[j])for k in range(8)):F.one}
targets=[];Plow={m:c for m,c in P.items()if sum(m)<=2}
for k,j in enumerate([0,4,7]):
 L=add(var(j),scale(var(11),-Fs[j]));targets.append(add(add(mul(Plow,L),scale(lowcomb[k],-F.one)),scale(lowcomb[3],Fs[j])))
mons=sorted({m for q in sources+targets for m in q},key=lambda m:(-sum(m),m));assert len(mons)==54
def vector(c):
 out=(c.a.a,c.a.b,c.b.a,c.b.b);assert all(not x.imag for x in out);return out
delta=H.square;S0,S1=F.square.a,F.square.b
def eta(q):a,b,c,d=q;return(b*delta,a,d*delta,c)
def rr(q):a,b,c,d=q;return(c*S0+d*S1*delta,c*S1+d*S0,a,b)
z4=(B.zero,)*4;columns=[]
for q in sources:
 q={m:vector(c)for m,c in q.items()};variants=[q,{m:eta(c)for m,c in q.items()},{m:rr(c)for m,c in q.items()}];variants.append({m:eta(c)for m,c in variants[2].items()})
 for q in variants:columns.append([c for m in mons for c in q.get(m,z4)])
rhs=[[c for m in mons for c in vector(q.get(m,F.zero))]for q in targets]
rowcx=fmpq_mpoly_ctx.get(('equation','t'),ordering='lex');sd=[{}for col in columns];td=[{}for col in rhs]
for i in range(4*len(mons)):
 entries=[col[i]for col in columns]+[col[i]for col in rhs];common=B.polynomial_one
 for c in entries:common=common*(c.den//common.gcd(c.den))
 for j,c in enumerate(entries):
  poly=c.real*(common//c.den);out=sd[j]if j<len(columns)else td[j-len(columns)]
  for(e,),co in poly.to_dict().items():out[(i,int(e))]=co
sourcepoly=[rowcx.from_dict(q)for q in sd];targetpoly=[rowcx.from_dict(q)for q in td];tt=rowcx.gens()[1]
multiplier=(tt**2-4)*(625*tt**4-3074*tt**2+7921)
aw=data['A_witness'];assert aw['status']=='PASS'and len(aw['identities'])==3
for h,identity in enumerate(aw['identities']):
 answer=rowcx.constant(0)
 for j,e,c in identity:answer+=sourcepoly[j]*tt**e*fmpq(c)
 assert answer==targetpoly[h]*multiplier,('Full216equationQQpolynomialidentity',h)
 print('ORIGINAL_FILTERED_A_LINEAR_NECESSITY_EXACT_PASS',h,'SECONDS',time.monotonic()-start,flush=True)
# The original J action already checked on the entire N(t), not only the
# constructed points. Its B action preserves mu and flips r, independently
# of unknown A/D. Its A<-D block and the exact family covariance force D=GW.
MM=s.Matrix(M);AA=[0,4,7,11];DD=[3,5,6,10];BC=[1,2,8,9]
assert MM.extract(AA,AA+BC)==s.zeros(4,8)and s.factor(MM.extract(AA,DD).det())==1
bvec={1:(F.one-r)/4,2:lambdaF,8:(F.one+3*r)/8,9:mu}
jB={i:-sum((F(B(M[i][j]))*bvec[j]for j in BC if M[i][j]),F.zero)for i in BC}
assert 3*jB[1]+2*jB[8]==F.one and jB[9]==mu and -jB[1]+2*jB[8]==-r
assert g and g**3==f*f.conjugate()
Fvec=[Fs[0],Fs[4],Fs[7],F.one]
for row,co in zip(AA,Fvec):
 assert -sum((F(B(M[row][j]))*Gs[j]for j in DD if M[row][j]),F.zero)==g*co.conjugate()
print('ORIGINAL_J_FORCES_ALL_D_LINEAR_RELATIONS_PASS',flush=True)
# Verify the remaining two-variable reduction by a fixed-matrix rank
# certificate. A nonzero exact functional supplies the upper rank bound;
# a good finite-field specialization supplies only a lower rank bound.
zz=(0,0);values={1:{zz:(F.one-r)/4},2:{zz:lambdaF},8:{zz:(F.one+3*r)/8},9:{zz:mu},11:{(1,0):F.one}}
values.update({j:{(1,0):c}for j,c in Fs.items()});values.update({j:{(0,1):c}for j,c in Gs.items()})
pf2=pfaffians(matrix(values),2);P2=pf2(tuple(range(6)))
residual=[mul(P2,{(1,1):F.one,zz:-F.one}),mul(P2,{(3,0):F.one,zz:-f})]
maxdeg=max(sum(m)for q in residual for m in q);two=[]
for ix in itertools.combinations(range(12),8):
 q=pf2(ix)
 if not q:continue
 deg=max(map(sum,q));char=next(iter((a+2*b)%3 for a,b in q));assert all((a+2*b)%3==char for a,b in q)
 for a in range(maxdeg-deg+1):
  for b in range(maxdeg-deg-a+1):
   if(char+a+2*b)%3==0:two.append({(i+a,j+b):c for(i,j),c in q.items()})
mon2=sorted({m for q in two+residual for m in q});assert len(mon2)==10
functional={}
for a,b in mon2:assert(a-b)%3==0;functional[(a,b)]=f**((a-b)//3)
assert all(functional.values())
for h,q in enumerate(two+residual):
 assert not sum((c*functional[m]for m,c in q.items()),F.zero),('ExactLaurentEvaluation',h)
prime,em,mm,rm=data['residual_embedding'];at=3;assert s.isprime(prime)
def sampleB(c):
 assert not c.imag
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(at,int(m[0]),prime)for m,a in poly.to_dict().items())%prime
 den=ev(c.den);assert den;return ev(c.real)*pow(den,-1,prime)%prime
def sampleH(c):return(sampleB(c.a)+em*sampleB(c.b))%prime
def sampleF(c):return(sampleH(c.a)+rm*sampleH(c.b))%prime
assert em*em%prime==sampleB(H.square)and rm*rm%prime==sampleH(F.square)and sampleH(muH)==mm
_,rank=nmod_mat([[sampleF(q.get(m,F.zero))for m in mon2]for q in two],prime).rref();assert rank==9
print('ORIGINAL_TWO_VARIABLE_RESIDUAL_EXACT_UPPER_BOUND_AND_FIXED_MATRIX_RANK9_PASS',flush=True)
report={'status':'PASS','scope':'COMPLETE over the geometric GENERIC POINT of Q=b²+c²+tbc: exactly12 normalized rank6 cyclic candidates, all AS4, two isomorphism classes per generic fixedt; full generic elliptic isomorphism invariant(T,Y), gradedAutGm. Not all closedt, not generalx/yQ, not global classification.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_B_necessity_identities':4,'all_t_Bzero_exclusion':True,'original_quartic_syzygies':72,'original_boundary_identities':4,'original_highest_degree_matches':165,'filtered_equations':216,'exact_A_linear_identities':3,'A_multiplier':'(t²-4)*(625t⁴-3074t²+7921)','D_necessity':'fulloriginalJ,mu fixed/r flipped,unimodularA<-Dandexactfamilycovariance','two_variable_exact_functional':True,'two_variable_fixed_matrix_rank':rank,'two_variable_monomials':10,'normalized_generic_candidates':12,'generic_AS_classes_per_fixed_t':2,'full_generic_invariants':'T=t²,Y=t*eta;Y²=T(T-4)(4T-7)','graded_Aut':'Gm','generic_AS_dependency':'scalar_quarter_two_point_balanced_nondeg_binary_generic_family','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['All closedparameter Koszulness/exceptional values remain open.','General x/y corrections and other global strata/coverage/audits remain open.','Only graded automorphism group determined.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS COMPLETE_GENERIC_BINARY_PROJECTION_12_CANDIDATES_TWO_AS_CLASSES_ELLIPTIC_ISOMORPHISMS',time.monotonic()-start,flush=True)
