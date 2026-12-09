import sys,json,time,gc
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from exact_polynomial_span import certify_polynomial_span
rec=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());x=s.symbols('x:12');R,*v=ring(list(x),s.QQ);loc={str(q):q for q in x};Q=[R.from_expr(s.sympify(q,locals=loc))for q in rec['Schur_constraints']];P=R.from_expr(s.sympify(rec['Pfaffian_numerator'],locals=loc));actions=rec['actions'];prime=1000000021;proved=[]
def character(a,chi):return a['character_sign']if chi==-1 else 1
def actmon(m,a):
 mm=[0]*12;sign=1
 for j,e in enumerate(m):mm[a['maps'][j]]+=e;sign*=a['signs'][j]**e
 return tuple(mm),sign
@lru_cache(maxsize=100000)
def canonical(m,chi):
 images=[(actmon(m,a),character(a,chi))for a in actions];small=min(q[0][0]for q in images);weight=sum(q[0][1]*q[1]for q in images if q[0][0]==small);return small,weight

def compressed(p,chi):
 out={}
 for m,c in p.terms():
  mm,weight=canonical(m,chi)
  if weight:out[mm]=out.get(mm,R.domain.zero)+c*weight
 return R.from_dict(out)
def projection(p,chi):
 out=R.zero
 for a in actions:
  data={}
  for m,c in p.terms():mm,sign=actmon(m,a);data[mm]=c*sign*character(a,chi)
  out+=R.from_dict(data)
 return out

def monomial(indices):
 p=R.one
 for j in indices:p*=v[j]
 return p

def mod(c):
 q=s.QQ.to_sympy(c);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
for lowdegree in (6,):
 for target_char in(-1,):
  start=time.monotonic();source_char=-target_char;sources=[];labels=[];seen=set()
  for j,q in enumerate(Q):
   for aa in combinations_with_replacement(range(3,12),2):
    for ll in combinations_with_replacement(range(3),lowdegree+1):
     mult=aa+ll;cp=compressed(q*monomial(mult),source_char)
     if not cp:continue
     scale=cp.terms()[0][1];cp=cp.quo_ground(scale);key=tuple(cp.terms())
     if key in seen:continue
     seen.add(key);sources.append(cp);labels.append({'quadratic':j,'multiplier':mult,'scale':str(scale)})
  ls=[];lraw=[];lseen=set()
  for j in range(3,12):
   for ll in combinations_with_replacement(range(3),lowdegree):
    mm=monomial((j,)+ll);lp=projection(mm,target_char)
    if not lp:continue
    kk=tuple(lp.monic().terms())
    if kk in lseen:continue
    lseen.add(kk);ls.append(lp);lraw.append(mm)
  targets=[compressed(P*mm,source_char)for mm in lraw];mons=sorted({m for p in sources+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
  def row(p):
   rr=[0]*len(mons)
   for m,c in p.terms():rr[idx[m]]=mod(c)
   return rr
  M=nmod_mat([row(p)for p in sources],prime);td=[row(p)for p in targets];print('PROJECTED_MATRIX',lowdegree,target_char,M.nrows(),M.ncols(),'TARGETS',len(targets),flush=True);E,rank=M.rref();del M;gc.collect();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];res=nmod_mat(td,prime)-nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in td],prime)*E;del E;N,dim=res.transpose().nullspace();candidates=[]
  for col in range(dim):
   co=[_integer_rational_reconstruction(int(N[j,col]),prime,s.ZZ)for j in range(len(targets))]
   if any(a is None for a in co):continue
   L=sum((R.domain.convert(c)*p for c,p in zip(co,ls)),R.zero)
   if L:candidates.append(L)
  print('PROJECTED_LINEAR_SPACE',lowdegree,target_char,dim,'CANDIDATES',list(map(str,candidates)),flush=True)
  report={'lowdegree':lowdegree,'target_character':target_char,'source_character':source_char,'source_labels':labels,'shape':[len(sources),len(mons)],'rank':rank,'GFnullity':dim,'kernel_vectors':[[int(N[j,k])for j in range(len(targets))]for k in range(dim)],'target_L_polynomials':list(map(str,ls)),'prime':prime,'candidates':list(map(str,candidates))}
  if candidates:
   ct=[compressed(P*L,source_char).quo_ground(R.domain(6))for L in candidates]
   try:
    certificate=certify_polynomial_span(sources,ct,max_primes=8);fullsources={}
    for L,identity in zip(candidates,certificate['identities']):
     answer=R.zero
     for item in identity:
      j=item['source']
      if j not in fullsources:
       lab=labels[j];fullsources[j]=projection(Q[lab['quadratic']]*monomial(lab['multiplier']),source_char).quo_ground(R.domain.convert(s.Rational(lab['scale'])))
      answer+=R.domain.convert(s.Rational(item['coefficient']))*fullsources[j]
     assert answer==P*L,'FullQQidentityfailedafterprojection';proved.append(L)
    report['exact_certificate']=certificate;report['full_QQ_identity_verified']=True;print('PROJECTED_P_LINEAR_EXACT_PASS',lowdegree,target_char,flush=True)
   except AssertionError as exc:report['exact_failure']=str(exc);print('PROJECTED_EXACT_REJECT',str(exc),flush=True)
  report['elapsed_seconds']=time.monotonic()-start;Path('work/1244_lambda3_prime2_projected_a'+str(lowdegree)+'_chi'+str(target_char)+'_report.json').write_text(json.dumps(report,indent=2)+'\n');del sources,targets,N;gc.collect()
 print('PROJECTED_LEVEL_COMPLETE',lowdegree,'PROVED_LINEAR_COUNT',len(proved),flush=True)
