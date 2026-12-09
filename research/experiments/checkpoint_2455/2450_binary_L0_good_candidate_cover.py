"""Exact numeric flags on both t²=7 fibers; auxiliary cycles may ramify."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
K=s.QQ.algebraic_field(s.I,s.sqrt(2),s.sqrt(3),s.sqrt(5));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2)*(3+s.I)/2);delta=K.from_sympy(s.sqrt(6)*(1+s.I)/2);assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(5)))==0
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

flags=json.loads(Path('work/2448_binary_L0_good_finite_flags.json').read_text());assert len(flags['results'])==2
case_results=[]
for sigma in [1,-1]:
 label='T_imag_plus'if sigma==1 else'T_imag_minus';tt=K.from_sympy(s.sqrt(2)*(3+sigma*s.I)/2);eta=K.from_sympy(3*s.sqrt(2)*(1+3*sigma*s.I)/2);rr=K.from_sympy(s.sqrt(15)*(4-7*sigma*s.I)/65);T=tt*tt;Ad=T*T-25*T+36;Bd=T*T-23*T+40;mu=(-tt*Bd+6*eta)/(4*Ad);memo.clear();powers={0:K.one}
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 assert mapH(ns['S'])==rr*rr
 from functools import lru_cache
 parameter=ns['t'];T=tt*tt
 def param(expr):return sum((K.convert(c)*power(int(m[0]))for m,c in s.Poly(expr,parameter,domain=s.QQ).terms()),K.zero)
 N=[[param(c)for c in row]for row in ns['N']];Fs={j:mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))for j in [0,4,7]};Gs={j:mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))for j in [3,5,6,10]};ff=mapF(ns['f']);gg=mapF(ns['g']);assert ff and gg
 assert mu==mapF(ns['mu']);lam=mapF(ns['lambdaF']);assert lam==-(T-6)*(mu+tt/4)
 Ad=T*T-25*T+36;Bd=T*T-23*T+40;Cmu=(T-1)*(T*T-20*T+28);assert Ad and Cmu and T*T-8*T+25==K.zero
 assert T-2 and Ad and Cmu and T-4
 assert (8*tt*Bd)**2-64*Ad*Cmu==2304*(T-4)*(4*T-7)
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
  print('CLOSED_L0_GOOD_ORIGINAL_P_A_LINEAR_NECESSITY_PASS',h,'SECONDS',time.monotonic()-start,flush=True)
 MM=[[param(c)for c in row]for row in ns['M']];AA=[0,4,7,11];DD=[3,5,6,10];BC=[1,2,8,9];fv=[Fs[0],Fs[4],Fs[7],K.one];fbar=[mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]).conjugate())for j in [0,4,7]]+[K.one]
 for row,co in zip(AA,fbar):assert -sum((MM[row][j]*Gs[j]for j in DD),K.zero)==gg*co
 assert gg**3==ff*mapF(ns['f'].conjugate());jB={i:-sum((MM[i][j]*Bv[j]for j in BC),K.zero)for i in BC};assert 3*jB[1]+2*jB[8]==K.one and jB[9]==mu and -jB[1]+2*jB[8]==-rr
 print('CLOSED_L0_GOOD_ORIGINAL_J_FORCES_D_LINEARS_PASS',flush=True)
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
 flag=next(c for c in flags['results']if c['T_imag_sign']==sigma);prime,im,m2,m3,m5,theta,tm=flag['embedding']
 def sample(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 _,rank=nmod_mat([[sample(q.get(m,K.zero))for m in mons]for q in sources],prime).rref();assert rank==len(mons)-1
 print('CLOSED_L0_GOOD_EXACT_RESIDUAL_RANK_PASS',rank,'MONOMS',len(mons),flush=True)

 case_results.append({'case':label,'status':'PASS','normalized_closed_candidates':6,'original_closed_A_necessary_identities':3,'D_by_original_J':True,'two_variable_exact_functional':True,'two_variable_fixed_rank':rank,'two_variable_monomials':len(mons),'original_constructed_SS_P_nonzero':True,'finite_flag_dependency_nonzero_norms':flag['nonzero_pivot_norms']})
 Path('work/2450_binary_L0_good_candidate_cover.json').write_text(json.dumps({'status':'PARTIAL'if len(case_results)<2 else'PASS','scope':'EntireclosedL0_GOODcandidatecoverwithtwoMUvalues,6pointseach;companionflagsbothASbycyclicapolarrecognition','cases':case_results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
 print('PASS CLOSED_L0_GOOD_SIX_CANDIDATES_IN_CASE',label,'SECONDS',time.monotonic()-start,flush=True)
print('PASS ENTIRE_CLOSED_L0_GOOD_TWELVE_CANDIDATES_TWO_CLASSES',time.monotonic()-start,flush=True)
