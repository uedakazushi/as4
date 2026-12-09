import sys,json,sympy as s,time
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
v=s.symbols('v:15');a=s.Symbol('a');xx=s.symbols('x:12');R,*rv=ring([v[0],v[1],v[6],a,v[2],v[3],v[5],v[9],v[10],v[13]],s.QQ);RX,*_=ring(list(xx),s.QQ);locx=dict(zip(map(str,xx),xx));locv=dict(zip(map(str,v),v));axis={v[7]:-v[2],v[8]:2*v[10],v[4]:2*v[5]+a};old=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());data=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());images=[R.from_expr(s.expand(s.sympify(p,locals=locv).subs(axis,simultaneous=True)))for p in old['new_coordinates']]
def sub(p):
 out=R.zero
 for m,c in p.terms():
  term=R(c)
  for q,e in zip(images,m):
   if e:term*=q**e
  out+=term
 return out
Q=[sub(RX.from_expr(s.sympify(p,locals=locx)))for p in data['Schur_constraints']+data['reduced_Q5']];P=sub(RX.from_expr(s.sympify(old['Pfaffian_numerator'],locals=locx)));E=rv[3]+4*rv[6]+4*rv[8]+4*rv[9]-4*rv[7];target=P*E;degree=7;sources=[];labels=[];start=time.monotonic()
for j,p in enumerate(Q):
 if not p:continue
 degrees={sum(m)for m in p.monoms()};assert len(degrees)==1;total=degrees.pop();maxodd=max(sum(m[3:])for m in p.monoms());parity=maxodd%2;missing=degree-total
 for od in range(min(missing,4-maxodd)+1):
  if(od+parity)%2:continue
  for oo in combinations_with_replacement(range(3,10),od):
   for ll in combinations_with_replacement(range(3),missing-od):
    mult=ll+oo;pp=p
    for k in mult:pp*=rv[k]
    sources.append(pp);labels.append({'constraint':j,'multiplier':mult})
mons=sorted({m for p in sources+[target]for m in p.monoms()});index={m:j for j,m in enumerate(mons)};prime=1009

def row(p):
 rr=[0]*len(mons)
 for m,c in p.terms():q=s.QQ.to_sympy(c);rr[index[m]]=int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
 return rr
print('AXIS_P_E_D7_MATRIX',len(sources),len(mons),flush=True);M=nmod_mat([row(p)for p in sources],prime);N,rank=M.rref();del M;piv=[next(j for j in range(N.ncols())if N[k,j])for k in range(rank)];td=row(target);rem=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(N.nrows()-rank)],prime)*N;member=not any(rem[0,j]for j in range(rem.ncols()));print('AXIS_P_E_D7_GF_MEMBER',member,'RANK',rank,'SECONDS',time.monotonic()-start,flush=True);del N;report={'scope':'AxisC=Dzero,homogeneousQQnecessarysources;degree7targetPnum*E. NoAactiveassumption.','source_labels':labels,'GF_member':member,'GF_rank':rank,'source_count':len(sources),'monomial_count':len(mons)}
if member:report['exact_certificate']=certify_polynomial_span(sources,[target],max_primes=12);print('AXIS_P_E_D7_FULL_QQ_PASS',flush=True)
Path('work/1352_lambda3_axis_P_E_degree7_identity_report.json').write_text(json.dumps(report,indent=2)+'\n')
