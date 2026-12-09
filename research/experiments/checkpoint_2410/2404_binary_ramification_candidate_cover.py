"""Entire closed rank-six candidate cover at t²=7/4, over exact ANP numbers."""
from pathlib import Path
src=Path('work/2403_binary_ramification_finite_flag.py').read_text();exec(compile(src[:src.index('data=json.loads')],'work/2403_cover_setup','exec'))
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
data=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz').read_bytes()));sy=data['quartic_syzygies'];aw=data['A_witness'];need=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz').read_bytes()));bw=need['boundary_witness']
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
assert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),K.zero)
flag=json.loads(Path('work/2403_binary_ramification_finite_flag.json').read_text());prime,im,m5,m7,theta,tm=flag['embedding_for_pivots_only']
def sample(co):
 out=0
 for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
 return out
_,rank=nmod_mat([[sample(q.get(m,K.zero))for m in mons]for q in sources],prime).rref();assert rank==len(mons)-1
print('CLOSED_RAMIFICATION_EXACT_RESIDUAL_RANK_PASS',rank,'MONOMS',len(mons),flush=True)
report={'status':'PASS','scope':'Entire t²=7/4 rank6 cyclic candidate fiber, six normalized candidates/one freeS3orbit. Companion exact finiteKoszulflag PASS; AS recognition and full normalizer argument documented separately.','parameter':'t=+sqrt7/2; conjugation and tflip cover -sqrt7/2','mu':'3t/20','r_square':'-9/5','original_A_necessary_identities':3,'A_multiplier':'(t²-4)*(625t⁴-3074t²+7921), nonzero at t²7/4','B_necessity_dependency':'permanent originalQQ[t,v]fourquadrics/all-tBzeroexclusion','D_linears_by_original_J':True,'two_variable_exact_functional':True,'two_variable_fixed_matrix_rank':rank,'two_variable_monomials':len(mons),'constructed_original_SS_P_nonzero':True,'normalized_closed_candidates':6,'AS_classes_expected_per_sign':1,'graded_Aut_expected':'Gm','elapsed_seconds':time.monotonic()-start}
Path('work/2404_binary_ramification_candidate_cover.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_RAMIFIED_BINARY_SIX_CANDIDATE_COVER',time.monotonic()-start,flush=True)
