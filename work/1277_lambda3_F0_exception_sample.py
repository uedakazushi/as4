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
rows=[coefficients(p)for p in sources];target=coefficients(P);prime=1009;sample=3*pow(2,-1,prime)%prime

def modf(co):
 def evalp(pp):
  ans=0
  for c in reversed(pp.coeffs()):
   q=s.Rational(str(c));ans=(ans*sample+int(q.p)*pow(int(q.q)%prime,-1,prime))%prime
  return ans
 assert not co.b;return evalp(co.a)*pow(evalp(co.d),-1,prime)%prime

results=[]
ii=next(j for j in range(1009)if j*j%1009==1008)
for value in(s.Integer(ii*pow(2,-1,1009)%1009),s.Integer(-ii*pow(2,-1,1009)%1009)):
 sample=int(value.p)*pow(int(value.q)%prime,-1,prime)%prime;numeric=[[modf(row.get(j,K.zero))for j in range(len(mons))]for row in rows];MM=nmod_mat(numeric,prime);E,rank=MM.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=[modf(target.get(j,K.zero))for j in range(len(mons))];res=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],prime)*E;member=not any(res[0,j]for j in range(res.ncols()));print('F0_GENERIC_SAMPLE_FIELD_RANK',value,rank,'P_MEMBER',member,flush=True);results.append({'n':str(value),'rank':rank,'member':member})
Path('work/1277_lambda3_F0_generic_sample_ranks_report.json').write_text(json.dumps(results,indent=2)+'\n')
