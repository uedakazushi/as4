import resource,random,time
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
exec(open('code/verify_scalar_quarter_ten_weight_generic_frobenius.py').read().split("print('G3 BUILT'")[0])
from pathlib import Path
import json
from sympy.polys.matrices import DomainMatrix
D0=s.Poly(u*(1+4*u**4),u,domain=s.QQ_I);m3=M3.to_list();rows=[]
for a in range(6):
 for j in range(10):
  row=[K.zero]*16
  for b,c in product(range(4),repeat=2):
   val=EE[4*b+c][j]
   if val:
    for k in range(4):row[4*k+c]+=val*m3[4*a+b][k]
  rows.append(row)
G4=DomainMatrix.from_list(rows,K);top=DomainMatrix.from_list([[K.one if a==b else K.zero]for a,b in product(range(4),repeat=2)],K);assert(G4*top).is_zero_matrix
records=[]
for degree,G,rank in[(3,G3,20),(4,G4,15)]:
 sample=DomainMatrix.from_Matrix(G.to_Matrix().subs(u,1).applyfunc(s.expand)).convert_to(s.QQ_I);gcdpoly=s.Poly(0,u,domain=s.QQ_I);mrecs=[]
 for trial in range(8):
  rng=random.Random(1000*degree+trial);rorder=list(range(G.shape[0]));corder=list(range(G.shape[1]));rng.shuffle(rorder);rng.shuffle(corder);test=sample.extract(rorder,corder);_,ci=test.rref();ci=list(ci);assert len(ci)==rank;_,ri=test.extract(list(range(test.shape[0])),ci).transpose().rref();rs=[rorder[j]for j in ri];cs=[corder[j]for j in ci];start=time.monotonic();det=G.extract(rs,cs).det();expr=s.cancel(K.to_sympy(det));num,den=expr.as_numer_denom();P=s.Poly(num,u,domain=s.QQ_I);assert not P.is_zero;gcdpoly=s.gcd(gcdpoly,P);bad=gcdpoly
  while bad.degree()>0:
   gg=s.gcd(bad,D0)
   if gg.degree()==0:break
   bad=bad.exquo(gg)
  print('DEGREE',degree,'TRIAL',trial,'SECONDS',round(time.monotonic()-start,2),'DEGREE_NUMERATOR',P.degree(),'COMMON_BAD_DEGREE',bad.degree(),flush=True);mrecs.append({'rows':rs,'columns':cs,'minor':str(expr)})
  if bad.degree()==0:break
 records.append({'degree':degree,'rank':rank,'records':mrecs,'common_gcd':str(gcdpoly.as_expr()),'unresolved_factor':str(bad.as_expr())})
 Path('work/566_global_frobenius_minors.json').write_text(json.dumps(records,indent=2)+'\n')
