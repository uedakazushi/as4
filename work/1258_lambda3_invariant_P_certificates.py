import sys,json,gc,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
from flint import nmod_mat
from exact_polynomial_span import certify_polynomial_span
rec=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());orig=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());x=s.symbols('x:12');R,*v=ring(list(x),s.QQ);loc={str(q):q for q in x};Q=[R.from_expr(s.sympify(p,locals=loc))for p in rec['Schur_constraints']+rec['reduced_Q5']];P=R.from_expr(s.sympify(orig['Pfaffian_numerator'],locals=loc));e2=R.from_expr(s.sympify(rec['e2'],locals=loc));e3=R.from_expr(s.sympify(rec['e3'],locals=loc));F=v[0]-v[1]+v[2];actions=rec['actions'];prime=1009

def actmon(m,a):
 mm=[0]*12;sgn=1
 for j,e in enumerate(m):mm[a['maps'][j]]+=e;sgn*=a['signs'][j]**e
 return tuple(mm),sgn
@lru_cache(maxsize=100000)
def canonical(m,chi):
 ims=[(actmon(m,a),a['character_sign']if chi==-1 else 1)for a in actions];small=min(p[0][0]for p in ims);return small,sum(p[0][1]*p[1]for p in ims if p[0][0]==small)
def compressed(p,chi):
 dd={}
 for m,c in p.terms():
  mm,w=canonical(m,chi)
  if w:dd[mm]=dd.get(mm,R.domain.zero)+c*w
 return R.from_dict(dd)
def projection(p,chi):
 out=R.zero
 for a in actions:
  dd={}
  for m,c in p.terms():mm,sgn=actmon(m,a);dd[mm]=c*sgn*(a['character_sign']if chi==-1 else 1)
  out+=R.from_dict(dd)
 return out

def monomial(indices):
 p=R.one
 for j in indices:p*=v[j]
 return p

def mod(co):
 q=s.QQ.to_sympy(co);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
cases={'e2_D8':(P*e2,8,-1),'e2F_D9':(P*e2*F,9,1),'e3_D9':(P*e3,9,-1)}
for name in(sys.argv[1:]or list(cases)):
 target,total,chi=cases[name];start=time.monotonic();maxodd=max(sum(m[3:])for m in target.monoms());tp=maxodd%2;sources=[];labels=[];seen=set()
 for j,p in enumerate(Q):
  if not p:continue
  degree=max(map(sum,p.monoms()));odddegree=max(sum(m[3:])for m in p.monoms());parity=odddegree%2
  for k in range(total-degree+1):
   if(k+parity)%2!=tp or k+odddegree>maxodd:continue
   for oo in combinations_with_replacement(range(3,12),k):
    for ll in combinations_with_replacement(range(3),total-degree-k):
     mult=oo+ll;cp=compressed(p*monomial(mult),chi)
     if not cp:continue
     scale=cp.terms()[0][1];cp=cp.quo_ground(scale);key=tuple(cp.terms())
     if key in seen:continue
     seen.add(key);sources.append(cp);labels.append({'constraint':j,'multiplier':mult,'scale':str(scale)})
 ct=compressed(target,chi).quo_ground(R.domain(6));mons=sorted({m for p in sources+[ct]for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
 def row(p):
  rr=[0]*len(mons)
  for m,c in p.terms():rr[idx[m]]=mod(c)
  return rr
 M=nmod_mat([row(p)for p in sources],prime);td=row(ct);print('INVARIANT_P_MATRIX',name,M.nrows(),M.ncols(),'SETUP',round(time.monotonic()-start,2),flush=True);E,rank=M.rref();del M;gc.collect();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];res=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],prime)*E;member=not any(res[0,j]for j in range(res.ncols()));del E,res;gc.collect();print('INVARIANT_P_MEMBER',name,member,'RANK',rank,'SECONDS',round(time.monotonic()-start,2),flush=True);report={'case':name,'shape':[len(sources),len(mons)],'rank':rank,'GF_member':member,'source_labels':labels,'target':str(target),'character':chi}
 if member:
  try:
   cert=certify_polynomial_span(sources,[ct],max_primes=12);answer=R.zero
   for item in cert['identities'][0]:
    lab=labels[item['source']];raw=Q[lab['constraint']]*monomial(lab['multiplier']);answer+=R.domain.convert(s.Rational(item['coefficient']))*projection(raw,chi).quo_ground(R.domain.convert(s.Rational(lab['scale'])))
   assert answer==target;report['status']='QQfullidentityPASS';report['exact_certificate']=cert;print('FULL_QQ_INVARIANT_P_IDENTITY_PASS',name,flush=True)
  except AssertionError as exc:report['status']='QQidentitynotproved';report['exact_failure']=str(exc);print('INVARIANT_P_EXACT_REJECT',name,str(exc),flush=True)
 else:report['status']='BoundedGFspannegativeonly'
 report['elapsed_seconds']=time.monotonic()-start;Path('work/1258_lambda3_'+name+'_report.json').write_text(json.dumps(report,indent=2)+'\n');del sources,ct;gc.collect()
