import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
from flint import fmpq,fmpq_poly,nmod_mat
from exact_gaussian_univariate import GaussianUnivariateField,GaussianFraction
rec=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());orig=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());xx=s.symbols('x:12');z=s.symbols('z:10');R,*v=ring(list(z),s.QQ);keepodd=[3,4,5,6,8,9,10,11];su={xx[0]:z[0],xx[1]:z[1]+z[0]/2,xx[2]:z[1]-z[0]/2,**{xx[j]:z[k+2]for k,j in enumerate(keepodd)},xx[7]:-z[4]};loc={str(q):q for q in xx};Q=[R.from_expr(s.expand(s.sympify(p,locals=loc).subs(su,simultaneous=True)))for p in rec['Schur_constraints']+rec['reduced_Q5']];P=R.from_expr(s.expand(s.sympify(orig['Pfaffian_numerator'],locals=loc).subs(su,simultaneous=True)));sources=[];labels=[]
for j,p in enumerate(Q):
 if not p:continue
 degree=max(sum(m[2:])for m in p.monoms());parity=degree%2
 if degree==2:
  for k in range(2,10):sources.append(p*v[k]);labels.append({'constraint':j,'multiplier':[k]})
 elif degree==3 and parity==1:sources.append(p);labels.append({'constraint':j,'multiplier':[]})
 else:raise AssertionError(('Unexpectedodddegree',j,degree))
mons=sorted({m[2:]for p in sources+[P]for m in p.monoms()});index={m:j for j,m in enumerate(mons)};n=s.Symbol('n');K=GaussianUnivariateField(n)
def coefficients(p):
 dd={}
 for mon,co in p.terms():
  key=mon[2:];powers=dd.setdefault(key,{})
  powers[mon[1]]=powers.get(mon[1],s.QQ.zero)+co
 out={}
 for mon,powers in dd.items():
  coeff=[fmpq(0)]*(max(powers)+1)
  for degree,co in powers.items():coeff[degree]=fmpq(str(co))
  out[index[mon]]=GaussianFraction(K,fmpq_poly(coeff),fmpq_poly(),fmpq_poly([1]))
 return out
rows=[coefficients(p)for p in sources];target=coefficients(P);prime=1009;sample=5*pow(2,-1,prime)%prime

def modf(co):
 def evalp(pp):
  ans=0
  for c in reversed(pp.coeffs()):
   q=s.Rational(str(c));ans=(ans*sample+int(q.p)*pow(int(q.q)%prime,-1,prime))%prime
  return ans
 assert not co.b;return evalp(co.a)*pow(evalp(co.d),-1,prime)%prime
numeric=[[modf(row.get(j,K.zero))for j in range(len(mons))]for row in rows];MM=nmod_mat(numeric,prime);E,rank=MM.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];permutation=list(reversed(range(len(rows)))); ET,rankT=nmod_mat([numeric[j]for j in permutation],prime).transpose().rref();assert rank==rankT;rr=[permutation[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del MM,E,ET;print('F0_UNIVARIATE_SOURCE',len(sources),len(mons),'RANK',rank,flush=True)
A=[[rows[j].get(col,K.zero)for j in rr]+[target.get(col,K.zero)]for col in piv];NG=[[numeric[j][col]for j in rr]+[modf(target.get(col,K.zero))]for col in piv];start=time.monotonic()
for k in range(rank):
 chosen=next(i for i in range(k,rank)if NG[i][k]);A[k],A[chosen]=A[chosen],A[k];NG[k],NG[chosen]=NG[chosen],NG[k];inv=K.one/A[k][k];gg=pow(NG[k][k],-1,prime)
 for j in range(k,rank+1):A[k][j]=A[k][j]*inv;NG[k][j]=NG[k][j]*gg%prime
 active=[j for j in range(k+1,rank+1)if A[k][j]]
 for i in range(k+1,rank):
  factor=A[i][k];gg=NG[i][k]
  if factor:
   for j in active:A[i][j]=A[i][j]-factor*A[k][j]
   A[i][k]=K.zero
  if gg:
   for j in range(k+1,rank+1):NG[i][j]=(NG[i][j]-gg*NG[k][j])%prime
   NG[i][k]=0
 if k%10==0:print('F0_FIELD_ELIMINATION',k,'SECONDS',round(time.monotonic()-start,2),flush=True)
solution=[K.zero]*rank
for i in range(rank-1,-1,-1):solution[i]=A[i][-1]-sum((A[i][j]*solution[j]for j in range(i+1,rank)if A[i][j]),K.zero)
for col in range(len(mons)):assert sum((rows[j].get(col,K.zero)*solution[k]for k,j in enumerate(rr)),K.zero)==target.get(col,K.zero),('QQfieldidentityfailed',col)
print('F0_EXACT_FUNCTION_FIELD_IDENTITY_PASS',flush=True);D=fmpq_poly([1])
for q in solution:D=(D*q.d)//D.gcd(q.d)
nums=[q.a*(D//q.d)for q in solution];assert all(not q.b for q in solution);lowG=fmpq_poly([fmpq(-1,4),0,1]);rest=D
while rest.degree()>0:
 gg=rest.gcd(lowG)
 if gg.degree()==0:break
 rest=rest//gg
unit=rest.degree()==0

def exprpoly(pp):return sum((s.Rational(str(c))*n**j for j,c in enumerate(pp.coeffs())),s.Integer(0))
print('F0_COMMON_DENOMINATOR',s.factor(exprpoly(D)),'UNIT',unit,flush=True);SR,*sv=ring([n,*z[2:]],s.QQ)
def fullpoly(p):
 dd={}
 for mon,c in p.terms():
  mm=(mon[1],)+mon[2:];dd[mm]=dd.get(mm,s.QQ.zero)+c
 return SR.from_dict(dd)
def univpoly(pp):return SR.from_dict({(j,)+(0,)*8:s.QQ.from_sympy(s.Rational(str(c)))for j,c in enumerate(pp.coeffs())if c})
answer=univpoly(D)*fullpoly(P)
for num,j in zip(nums,rr):answer-=univpoly(num)*fullpoly(sources[j])
assert not answer;report={'status':'PASS','scope':'F0,Dcolumnzero,v0=1;exactQQpolynomialidentity D(n)*Pnum=sum polynomial(n)*source_j, n=v1−1/2.','denominator':str(s.factor(exprpoly(D))),'denominator_coefficients':list(map(str,D.coeffs())),'unit_on_lowopen':unit,'source_labels':labels,'selected_sources':rr,'multiplier_polynomials':[[str(c)for c in p.coeffs()]for p in nums],'full_QQ_polynomial_identity_verified':True,'sample_pivot_only_not_proof_assumption':True};Path('work/1276_lambda3_F0_univariate_linear_certificate_report.json').write_text(json.dumps(report,indent=2)+'\n');print('F0_FULL_QQ_POLYNOMIAL_IDENTITY_PASS',flush=True)
