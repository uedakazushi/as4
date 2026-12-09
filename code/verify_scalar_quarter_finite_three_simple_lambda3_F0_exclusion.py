"""Exact QQ exclusion of F=0 on the lambda3 nonzero-low-product locus."""
import json
from pathlib import Path
import sympy as s
import verify_scalar_quarter_finite_three_simple_lambda3_column_product as base
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1]
D=base.data;F=D['variables'][0]-D['variables'][1]+D['variables'][2]
assert all(base.act(F,a)in(F,-F)for a in D['actions'])
n=s.Symbol('n');zz=s.symbols('z2:10');R,*rv=ring([n,*zz],s.QQ);old=D['variables']
# x3,x4,x5,x6,x8,x9,x10,x11 correspond to z2,...,z9.
vals=[R.one,rv[0]+R(s.Rational(1,2)),rv[0]-R(s.Rational(1,2))]+[rv[1],rv[2],rv[3],rv[4],-rv[3],rv[5],rv[6],rv[7],rv[8]]
def sub(p):
 ans=R.zero
 for m,c in p.terms():
  t=R(c)
  for q,e in zip(vals,m):
   if e:t*=q**e
  ans+=t
 return ans
Q=list(map(sub,D['constraints']));P=sub(D['Pnum']);print('REBUILT',len(Q),len(P),flush=True)
sources=[];labels=[]
for j,p in enumerate(Q):
 if not p:continue
 deg=max(sum(m[1:])for m in p.monoms())
 if deg==2:
  for k in range(8):sources.append(p*rv[k+1]);labels.append({'constraint':j,'multiplier':[k+2]})
 elif deg==3:sources.append(p);labels.append({'constraint':j,'multiplier':[]})
 else:raise AssertionError((j,deg))
print('SOURCES',len(sources),flush=True)
def univ(co):return R.from_dict({(j,)+(0,)*8:s.QQ.from_sympy(s.Rational(c))for j,c in enumerate(co)if s.Rational(c)})
denoms=[]
for k in('1273','1276'):
 q=json.loads((ROOT/('certificates/scalar_quarter_finite_three_simple_lambda3_F0_identity_'+k+'.json')).read_text());assert q['source_labels']==labels;den=univ(q['denominator_coefficients']);ans=den*P
 for j,co in zip(q['selected_sources'],q['multiplier_polynomials']):ans-=univ(co)*sources[j]
 assert not ans,('REBUILT_IDENTITY_FAILED',k,len(ans));print('REBUILT_QQ_PASS',k,flush=True);denoms.append(den.as_expr())
x,y,g=s.gcdex(*denoms,n);assert s.expand(x*denoms[0]+y*denoms[1]-g)==0;assert s.expand(g-(n-s.Rational(1,2))*(n+s.Rational(1,2))**2)==0
report={'status':'PASS','scope':'Alllambda3rank-six/P!=0candidateswithv0*v1*v6!=0haveF=v0-v1+v6!=0.','normalizations':['S3aftercolumnproduct:Oa=v2+v7=0','topline:v0=1','F=0:v1=n+1/2,v6=n-1/2'],'QQ_polynomial_identities':2,'source_count':len(sources),'bezout_coefficients':[str(x),str(y)],'denominator_gcd':str(s.factor(g)),'limitations':['LowproductzeroandremainingFnonzero,ASregularityandisoAutopen;finite-threecount30/31.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_F0_exclusion_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('FULL_F0_EXCLUSION_PASS',flush=True)
