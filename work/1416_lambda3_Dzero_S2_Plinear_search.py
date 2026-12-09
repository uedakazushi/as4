import sys,json,gc,time,sympy as s
from pathlib import Path
from functools import lru_cache
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
rec=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());orig=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());xx=s.symbols('x:12');keep=[j for j in range(12)if j!=7];x=[xx[j]for j in keep];R,*v=ring(x,s.QQ);loc={str(q):q for q in xx};su={xx[7]:-xx[5]};Q=[R.from_expr(s.expand(s.sympify(q,locals=loc).subs(su)))for q in rec['Schur_constraints']+rec['reduced_Q5']];P=R.from_expr(s.expand(s.sympify(orig['Pfaffian_numerator'],locals=loc).subs(su)));action=next(a for a in rec['actions']if tuple(a['permutation'])==(0,2,1));maps=[];signs=[]
for old in keep:
 j=action['maps'][old];sgn=action['signs'][old]
 if j==7:j=5;sgn=-sgn
 maps.append(keep.index(j));signs.append(sgn)
epsilon=int(sys.argv[1]);total=int(sys.argv[2])if len(sys.argv)>2 else 9;assert epsilon in(-1,1);start=time.monotonic()
def actmon(m):
 mm=[0]*11;sgn=1
 for j,e in enumerate(m):mm[maps[j]]+=e;sgn*=signs[j]**e
 return tuple(mm),sgn
@lru_cache(maxsize=100000)
def canonical(m):
 mm,sgn=actmon(m)
 if m<mm:return m,1
 if mm<m:return mm,epsilon*sgn
 return m,1+epsilon*sgn
def compressed(q):
 out={}
 for m,c in q.terms():
  mm,w=canonical(m)
  if w:out[mm]=out.get(mm,R.domain.zero)+c*w
 return R.from_dict(out)
def act(q):return R.from_dict({actmon(m)[0]:c*actmon(m)[1]for m,c in q.terms()})
def projection(q):return q+epsilon*act(q)
def monomial(indices):
 q=R.one
 for j in indices:q*=v[j]
 return q
linear=[];seen=set()
for odd in range(3,11):
 for low in combinations_with_replacement(range(3),total-7):
  q=monomial((odd,)+low);q=q-epsilon*act(q)
  if not q:continue
  q=q.quo_ground(q.terms()[0][1]);key=tuple(q.terms())
  if key not in seen:seen.add(key);linear.append(q)
targets=[compressed(P*q).quo_ground(R.domain(2))for q in linear];sources=[];labels=[];seen=set()
for idx,q in enumerate(Q):
 if not q:continue
 degree=max(map(sum,q.monoms()));od=max(sum(m[3:])for m in q.monoms());missing=total-degree
 for odddegree in range(min(missing,4-od)+1):
  if(odddegree+od)%2!=0:continue
  for oo in combinations_with_replacement(range(3,11),odddegree):
   for ll in combinations_with_replacement(range(3),missing-odddegree):
    mult=ll+oo;cp=compressed(q*monomial(mult))
    if not cp:continue
    scale=cp.terms()[0][1];cp=cp.quo_ground(scale);key=tuple(cp.terms())
    if key in seen:continue
    seen.add(key);sources.append(cp);labels.append({'constraint':idx,'multiplier':list(mult),'scale':str(scale)})
mons=sorted({m for q in sources+targets for m in q.monoms()});index={m:j for j,m in enumerate(mons)};prime=1000000007
def row(q):
 out=[0]*len(mons)
 for m,c in q.terms():cc=s.QQ.to_sympy(c);out[index[m]]=int(cc.p)*pow(int(cc.q)%prime,-1,prime)%prime
 return out
print('D0_S2_PLINEAR_MATRIX',epsilon,total,len(sources),len(mons),'TARGETS',len(targets),'SETUP',time.monotonic()-start,flush=True);M=nmod_mat([row(q)for q in sources],prime);E,rank=M.rref();del M;gc.collect();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=[row(q)for q in targets];rem=nmod_mat(td,prime)-nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in td],prime)*E;del E;N,dim=rem.transpose().nullspace();vectors=[[_integer_rational_reconstruction(int(N[j,k]),prime,s.ZZ)for j in range(len(targets))]for k in range(dim)];assert all(c is not None for vec in vectors for c in vec);candidates=[sum((q*c for q,c in zip(linear,vec)),R.zero)for vec in vectors];print('D0_S2_PLINEAR_NULLITY',dim,'RANK',rank,'CANDIDATES',list(map(str,candidates)),'SECONDS',time.monotonic()-start,flush=True);report={'scope':'Dzeroonly,S2projectedPlinearnecessaryidentities','epsilon':epsilon,'total_degree':total,'candidates':list(map(str,candidates)),'source_labels':labels,'rank':rank,'matrix_shape':[len(sources),len(mons)]}
if candidates:
 ct=[compressed(P*q).quo_ground(R.domain(2))for q in candidates];cert=certify_polynomial_span(sources,ct,max_primes=12)
 for candidate,identity in zip(candidates,cert['identities']):
  answer=R.zero
  for item in identity:
   lab=labels[item['source']];answer+=R.domain.convert(s.Rational(item['coefficient']))*projection(Q[lab['constraint']]*monomial(lab['multiplier'])).quo_ground(R.domain.convert(s.Rational(lab['scale'])))
  assert answer==P*candidate
 report['exact_certificate']=cert;report['full_QQ_lift_verified']=True;print('D0_S2_PLINEAR_FULL_QQ_PASS',flush=True)
Path('work/1416_lambda3_Dzero_S2_Plinear_'+str(epsilon)+'_D'+str(total)+'_report.json').write_text(json.dumps(report,indent=2)+'\n')
