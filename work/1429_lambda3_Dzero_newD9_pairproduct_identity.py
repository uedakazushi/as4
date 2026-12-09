import sys,json,gc,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
from flint import nmod_mat
from exact_polynomial_span import certify_polynomial_span
rec=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());orig=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());xx=s.symbols('x:12');keep=[j for j in range(12)if j!=7];x=[xx[j]for j in keep];R,*v=ring(x,s.QQ);loc={str(q):q for q in xx};su={xx[7]:-xx[5]};Q=[R.from_expr(s.expand(s.sympify(p,locals=loc).subs(su)))for p in rec['Schur_constraints']+rec['reduced_Q5']];P=R.from_expr(s.expand(s.sympify(orig['Pfaffian_numerator'],locals=loc).subs(su)));e2=R.from_expr(s.expand(s.sympify(rec['e2'],locals=loc).subs(su)));target=P*e2;action=next(a for a in rec['actions']if tuple(a['permutation'])==(0,2,1));maps=[];signs=[]
for old in keep:
 j=action['maps'][old];sgn=action['signs'][old]
 if j==7:j=5;sgn=-sgn
 maps.append(keep.index(j));signs.append(sgn)
assert len(set(maps))==11;prime=1009;start=time.monotonic()
def actmon(m):
 mm=[0]*11;sgn=1
 for j,e in enumerate(m):mm[maps[j]]+=e;sgn*=signs[j]**e
 return tuple(mm),sgn
@lru_cache(maxsize=100000)
def canonical(m):
 mm,sgn=actmon(m)
 if m<mm:return m,1
 if mm<m:return mm,-sgn
 return m,1-sgn

def compressed(p):
 dd={}
 for m,c in p.terms():
  mm,w=canonical(m)
  if w:dd[mm]=dd.get(mm,R.domain.zero)+c*w
 return R.from_dict(dd)
def projection(p):
 dd={}
 for m,c in p.terms():mm,sgn=actmon(m);dd[mm]=c*sgn
 return p-R.from_dict(dd)
def monomial(indices):
 p=R.one
 for j in indices:p*=v[j]
 return p
vold=s.symbols('v:15');li=dict(zip(map(str,xx),xx));oldimages={j:s.sympify(text,locals=li)for j,text in zip(orig['free_original_indices'],orig['old_free_coordinates'])};LL=oldimages[0]*(oldimages[4]-2*oldimages[5]-oldimages[8]+2*oldimages[10]+4*oldimages[13])+2*(oldimages[1]-oldimages[6])*oldimages[2];Q.append(R.from_expr(s.expand(LL.subs(su))));extra=[]
for sign in(-1,1):extra+=json.loads(Path('work/1416_lambda3_Dzero_S2_Plinear_'+str(sign)+'_D9_report.json').read_text())['candidates']
Q.extend(R.from_expr(s.sympify(text,locals=loc))for text in extra);assert projection(target)==2*target;total=8;maxodd=max(sum(m[3:])for m in target.monoms());tp=maxodd%2;sources=[];labels=[];seen=set()
for j,p in enumerate(Q):
 if not p:continue
 degree=max(map(sum,p.monoms()));odddegree=max(sum(m[3:])for m in p.monoms());parity=odddegree%2
 for k in range(total-degree+1):
  if(k+parity)%2!=tp or k+odddegree>maxodd:continue
  for oo in combinations_with_replacement(range(3,11),k):
   for ll in combinations_with_replacement(range(3),total-degree-k):
    mult=oo+ll;cp=compressed(p*monomial(mult))
    if not cp:continue
    scale=cp.terms()[0][1];cp=cp.quo_ground(scale);key=tuple(cp.terms())
    if key in seen:continue
    seen.add(key);sources.append(cp);labels.append({'constraint':j,'multiplier':mult,'scale':str(scale)})
ct=compressed(target).quo_ground(R.domain(2));mons=sorted({m for p in sources+[ct]for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
def mod(c):
 q=s.QQ.to_sympy(c);return int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
def row(p):
 rr=[0]*len(mons)
 for m,c in p.terms():rr[idx[m]]=mod(c)
 return rr
M=nmod_mat([row(p)for p in sources],prime);td=row(ct);print('COLUMNZERO_PRODUCT_MATRIX',M.nrows(),M.ncols(),'SETUP',round(time.monotonic()-start,2),flush=True);E,rank=M.rref();del M;gc.collect();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];res=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],prime)*E;member=not any(res[0,j]for j in range(res.ncols()));del E,res;gc.collect();print('COLUMNZERO_PRODUCT_MEMBER',member,'RANK',rank,flush=True);report={'status':'GFboundedspanonly','member':member,'rank':rank,'source_labels':labels,'variables':list(map(str,x)),'maps':maps,'signs':signs,'target':str(target)}
if member:
 cert=certify_polynomial_span(sources,[ct],max_primes=12);answer=R.zero
 for item in cert['identities'][0]:
  lab=labels[item['source']];raw=Q[lab['constraint']]*monomial(lab['multiplier']);answer+=R.domain.convert(s.Rational(item['coefficient']))*projection(raw).quo_ground(R.domain.convert(s.Rational(lab['scale'])))
 assert answer==target;report['status']='QQfullidentityPASS';report['exact_certificate']=cert;print('FULL_QQ_COLUMNZERO_PRODUCT_IDENTITY_PASS',flush=True)
Path('work/1429_lambda3_columnzero_product_identity_report.json').write_text(json.dumps(report,indent=2)+'\n')
