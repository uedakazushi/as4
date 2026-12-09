from pathlib import Path
from itertools import combinations_with_replacement
from functools import lru_cache
import sympy as s,json
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
rec=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());x=s.symbols('x:12');R,*v=ring(list(x),s.QQ);loc={str(q):q for q in x};Q=[R.from_expr(s.sympify(q,locals=loc))for q in rec['Schur_constraints']+rec['reduced_Q5']];e2=R.from_expr(s.sympify(rec['e2'],locals=loc));e3=R.from_expr(s.sympify(rec['e3'],locals=loc));F=v[0]-v[1]+v[2];K=v[0]**2+v[1]**2+v[2]**2;lowprod=v[0]*v[1]*v[2];actions=rec['actions']
def actmon(m,a):
 mm=[0]*12;sgn=1
 for j,e in enumerate(m):mm[a['maps'][j]]+=e;sgn*=a['signs'][j]**e
 return tuple(mm),sgn
@lru_cache(maxsize=20000)
def canonical(m,chi):
 ims=[(actmon(m,a),a['character_sign']if chi==-1 else 1)for a in actions];small=min(p[0][0]for p in ims);return small,sum(p[0][1]*p[1]for p in ims if p[0][0]==small)
def compressed(p,chi):
 out={}
 for m,c in p.terms():
  mm,w=canonical(m,chi)
  if w:out[mm]=out.get(mm,R.domain.zero)+c*w
 return R.from_dict(out)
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
reports=[]
for name,eq,total,chi,lowtargets in(('e2_quad',e2,4,1,[K,F*F]),('e2_cubic',e2,5,-1,[lowprod,F**3,F*K]),('e3_quad',e3,5,1,[K,F*F]),('e3_cubic',e3,6,-1,[lowprod,F**3,F*K])):
 maxodd=max(sum(m[3:])for m in eq.monoms());parity=maxodd%2;sources=[];labels=[];seen=set()
 for j,q in enumerate(Q):
  if not q:continue
  degree=max(map(sum,q.monoms()));odddegree=max(sum(m[3:])for m in q.monoms());qp=odddegree%2
  if degree>total:continue
  for k in range(total-degree+1):
   if(k+qp)%2!=parity or k+odddegree>maxodd:continue
   ll=total-degree-k
   for oo in combinations_with_replacement(range(3,12),k):
    for low in combinations_with_replacement(range(3),ll):
     mult=oo+low;cp=compressed(q*monomial(mult),chi)
     if not cp:continue
     scale=cp.terms()[0][1];cp=cp.quo_ground(scale);key=tuple(cp.terms())
     if key in seen:continue
     seen.add(key);sources.append(cp);labels.append({'constraint':j,'multiplier':mult,'scale':str(scale)})
 actualtargets=[eq*p for p in lowtargets];targets=[compressed(p,chi).quo_ground(R.domain(6))for p in actualtargets];mons=sorted({m for p in sources+targets for m in p.monoms()});index={m:j for j,m in enumerate(mons)};rows=[]
 for p in sources+targets:
  row=[s.QQ.zero]*len(mons)
  for m,c in p.terms():row[index[m]]=c
  rows.append(row)
 M=DM(rows,(len(rows),len(mons)),s.QQ);N=M.transpose().nullspace().to_Matrix();candidates=[]
 for r in range(N.rows):
  beta=list(N[r,len(sources):]);
  if any(beta):candidates.append((r,beta))
 if candidates:
  B=s.Matrix([b for r,b in candidates]);indices=DM.from_Matrix(B.T).convert_to(s.QQ).rref()[1];chosen=[candidates[j]for j in indices]
 else:chosen=[]
 print('SMALL_INVARIANT_SYSTEM',name,len(sources),len(mons),'NECESSARY_LOW_FACTOR_SPACE',len(chosen),flush=True);out=[]
 for row,beta in chosen:
  polynomial=sum((R.domain.convert(c)*p for c,p in zip(beta,actualtargets)),R.zero);answer=R.zero;identity=[]
  for j,lab in enumerate(labels):
   co=-N[row,j]
   if not co:continue
   raw=Q[lab['constraint']]*monomial(lab['multiplier']);answer+=R.domain.convert(co)*projection(raw,chi).quo_ground(R.domain.convert(s.Rational(lab['scale'])));identity.append({'source':j,'coefficient':str(co)})
  assert answer==polynomial;factor=polynomial.exquo(eq);print('EXACT_INVARIANT_NECESSARY',name,s.factor(factor.as_expr()),flush=True);out.append({'factor':str(s.factor(factor.as_expr())),'identity':identity,'target_coefficients':list(map(str,beta))})
 reports.append({'name':name,'character':chi,'source_labels':labels,'shape':[len(sources),len(mons)],'results':out,'fullQQidentitiesverified':True})
Path('work/1257_lambda3_small_invariant_identities_report.json').write_text(json.dumps(reports,indent=2)+'\n');print('SMALL_INVARIANT_SEARCH_DONE',flush=True)
