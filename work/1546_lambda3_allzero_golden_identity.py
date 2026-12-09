import sys,json,sympy as s
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_grassmann import coordinate_data
D=build_model(False,'simple3_lambda3');v=D['symbols'];low={v[0]:0,v[1]:0,v[6]:0};_,B,_=coordinate_data(D);a,b,c,d=[s.expand(q.subs(low))for q in(B[0,2],B[0,3],B[0,4],B[1,2])];A=s.expand(-2*b*d+2*b*a+2*c*d-2*c*a-d*v[10]+4*d*a+v[5]*a+v[10]*a-4*a*a);F=s.expand(A*A+3*A*a*a+a**4);odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];R,*rv=ring(odd,s.QQ);rec=json.loads(Path('work/1528_lambda3_allzero_odd_rankthree_data.json').read_text());loc=dict(zip(map(str,v),v));Q=[R.from_expr(s.sympify(text,locals=loc))for text in rec['Q']];sources=[]
for q in Q:
 if not q:continue
 deg=max(map(sum,q.monoms()))
 for inds in combinations_with_replacement(range(9),4-deg):
  mon=R.one
  for idx in inds:mon*=rv[idx]
  sources.append(q*mon)
target=R.from_expr(F);print('GOLDEN_IDENTITY_INPUT','SOURCES',len(sources),'TARGET_TERMS',len(target),'A',s.factor(A),flush=True);report=certify_polynomial_span(sources,[target],max_primes=8);report.update({'A':str(A),'B02':str(a),'target':'A²+3A*B02²+B02⁴','scope':'FullQQhomogeneousidentity,necessaryallzero-rank3crosscondition,notfullclassification'});Path('work/1546_lambda3_allzero_golden_identity_report.json').write_text(json.dumps(report,indent=2)+'\n');print('ALLZERO_GOLDEN_FULL_QQ_IDENTITY_PASS',flush=True)
