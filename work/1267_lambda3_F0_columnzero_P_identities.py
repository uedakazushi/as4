from pathlib import Path
from itertools import combinations_with_replacement
from functools import lru_cache
import sympy as s,json,time
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
rec=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());orig=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());x=s.symbols('x:12');z=s.symbols('z:10');R,*v=ring(list(z),s.QQ);keepodd=[3,4,5,6,8,9,10,11];su={x[0]:z[0],x[1]:z[1]+z[0]/2,x[2]:z[1]-z[0]/2,**{x[j]:z[k+2]for k,j in enumerate(keepodd)},x[7]:-z[4]};loc={str(q):q for q in x};Q=[R.from_expr(s.expand(s.sympify(p,locals=loc).subs(su,simultaneous=True)))for p in rec['Schur_constraints']+rec['reduced_Q5']];P=R.from_expr(s.expand(s.sympify(orig['Pfaffian_numerator'],locals=loc).subs(su,simultaneous=True)));action=next(a for a in rec['actions']if tuple(a['permutation'])==(0,2,1));maps=[0,1];signs=[-1,1]
for old in keepodd:
 j=action['maps'][old];sgn=action['signs'][old]
 if j==7:j=5;sgn=-sgn
 maps.append(keepodd.index(j)+2);signs.append(sgn)
def actmon(m):
 mm=[0]*10;sgn=1
 for j,e in enumerate(m):mm[maps[j]]+=e;sgn*=signs[j]**e
 return tuple(mm),sgn
@lru_cache(maxsize=30000)
def canonical(m,chi):
 mm,sgn=actmon(m);sgn*=chi
 if m<mm:return m,1
 if mm<m:return mm,sgn
 return m,1+sgn
def compressed(p,chi):
 dd={}
 for m,c in p.terms():
  mm,w=canonical(m,chi)
  if w:dd[mm]=dd.get(mm,R.domain.zero)+c*w
 return R.from_dict(dd)
def projection(p,chi):
 dd={}
 for m,c in p.terms():mm,sgn=actmon(m);dd[mm]=c*sgn
 return p+chi*R.from_dict(dd)
def monomial(indices):
 p=R.one
 for j in indices:p*=v[j]
 return p
assert projection(P,-1)==2*P;print('F0_COLUMNZERO_P_TERMS',len(P),flush=True);reports=[];G=s.Poly(z[0]*(z[1]-z[0]/2)*(z[1]+z[0]/2),*z[:2],domain=s.QQ)
for k in range(6):
 for chi in(1,-1):
  start=time.monotonic();total=6+k;actualtargets=[P*v[0]**j*v[1]**(k-j)for j in range(k+1)if(-1)**(j+1)==chi]
  if not actualtargets:continue
  sources=[];labels=[];seen=set()
  for j,p in enumerate(Q):
   if not p:continue
   degree=max(map(sum,p.monoms()));odddegree=max(sum(m[2:])for m in p.monoms());parity=odddegree%2
   if degree>total:continue
   for oo in range(total-degree+1):
    if(oo+parity)%2!=1 or oo+odddegree>3:continue
    for odd in combinations_with_replacement(range(2,10),oo):
     for low in combinations_with_replacement(range(2),total-degree-oo):
      mult=odd+low;cp=compressed(p*monomial(mult),chi)
      if not cp:continue
      scale=cp.terms()[0][1];cp=cp.quo_ground(scale);key=tuple(cp.terms())
      if key in seen:continue
      seen.add(key);sources.append(cp);labels.append({'constraint':j,'multiplier':mult,'scale':str(scale)})
  targets=[compressed(p,chi).quo_ground(R.domain(2))for p in actualtargets];mons=sorted({m for p in sources+targets for m in p.monoms()});ix={m:j for j,m in enumerate(mons)};rows=[]
  for p in sources+targets:
   row=[s.QQ.zero]*len(mons)
   for m,c in p.terms():row[ix[m]]=c
   rows.append(row)
  M=DM(rows,(len(rows),len(mons)),s.QQ);N=M.transpose().nullspace().to_Matrix();candidates=[]
  for row in range(N.rows):
   beta=list(N[row,len(sources):])
   if any(beta):candidates.append((row,beta))
  if candidates:
   BB=s.Matrix([b for row,b in candidates]);rr=DM.from_Matrix(BB.T).convert_to(s.QQ).rref()[1];chosen=[candidates[j]for j in rr]
  else:chosen=[]
  print('F0_P_LOW_FACTOR_SPACE',k,chi,len(sources),len(mons),len(chosen),flush=True);result=[]
  for row,beta in chosen:
   pp=sum((R.domain.convert(co)*p for co,p in zip(beta,actualtargets)),R.zero);answer=R.zero;identity=[]
   for j,lab in enumerate(labels):
    co=-N[row,j]
    if not co:continue
    answer+=R.domain.convert(co)*projection(Q[lab['constraint']]*monomial(lab['multiplier']),chi).quo_ground(R.domain.convert(s.Rational(lab['scale'])));identity.append({'source':j,'coefficient':str(co)})
   assert answer==pp;factor=pp.exquo(P);ff=s.Poly(factor.as_expr(),*z[:2],domain=s.QQ)
   while ff.total_degree()>0:
    gg=s.gcd(ff,G)
    if gg.total_degree()==0:break
    ff=ff.exquo(gg)
   unit=ff.total_degree()==0;print('F0_EXACT_P_FACTOR',s.factor(factor.as_expr()),'UNIT_ON_LOWOPEN',unit,flush=True);result.append({'factor':str(s.factor(factor.as_expr())),'unit_on_lowopen':unit,'identity':identity,'target_coefficients':list(map(str,beta))})
  report={'degree_k':k,'character':chi,'shape':[len(sources),len(mons)],'source_labels':labels,'results':result,'scope':'F=v0−v1+v6=0,Oa=0,lowproduct!=0;fullQQidentities'};reports.append(report);Path('work/1267_lambda3_F0_P_identities_report.json').write_text(json.dumps(reports,indent=2)+'\n')
  if any(a['unit_on_lowopen']for a in result):print('F0_LOWOPEN_EXCLUDED_BY_QQ_P_IDENTITY',flush=True);raise SystemExit(0)
