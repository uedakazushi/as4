import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
from sympy.polys.matrices import DomainMatrix as DM
D=build_model(False,'simple3_lambda3');v=D['symbols'];h=s.Symbol('h');K=s.QQ_I
rec=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text());loc={str(x):x for x in v};Q=[s.sympify(p,locals=loc)for p in rec['quadratic_polynomials']];high=[v[j]for j in(11,12,14)];L=s.Matrix([[s.diff(p,x)for x in high]for p in Q]);sol=L.inv()*s.Matrix([-p.subs(dict.fromkeys(high,0))for p in Q]);report=[]
def red(p):
 poly=s.Poly(s.expand(p),h,domain=K);return s.expand(sum(c*s.Rational(1,2)**(m[0]//2)*h**(m[0]%2)for m,c in poly.terms()))
for sign in(1,-1):
 su={v[0]:0,v[1]:0,v[6]:1,v[2]:0,v[3]:0,v[7]:0,v[13]:h,v[10]:sign*s.I*h,v[5]:h,v[4]:-2*h,v[8]:2*sign*s.I*h,v[9]:(1+sign*s.I)*h};su.update({q:red(p.subs(su,simultaneous=True))for q,p in zip(high,sol)});Ccheck=D['matrix'].subs(su,simultaneous=True).applyfunc(red);KA=s.QQ.algebraic_field(s.sqrt(2),s.I);assert DM.from_Matrix(Ccheck.subs(h,s.sqrt(2)/2).applyfunc(s.expand)).convert_to(KA).rank()==6;P=red(D['pfaffian'].as_expr().subs(su,simultaneous=True));assert P!=0;C=D['matrix'].subs(su).applyfunc(s.expand);W=(D['frame']*C[:,:6]).applyfunc(s.expand);T=s.zeros(16,6)
 for j in range(6):
  for row in range(16):
   co=red(W[row,j]);dcount=int(row//4==3)+int(row%4==3);colpar=int(j>=3);power=(dcount+colpar)%2;coeff=co.coeff(h,power);assert s.expand(co-coeff*h**power)==0;exponent=power-dcount-colpar;assert exponent%2==0;T[row,j]=s.expand(coeff*s.Rational(1,2)**(exponent//2))
 rels=[[(j//4,j%4,K.from_sympy(T[j,k]))for j in range(16)if T[j,k]!=0]for k in range(6)];dims,stages=hilbert(rels,K,6);print('TWOZERO_CANDIDATE',sign,'P',P,'HIGHS',[(str(x),str(su[x]))for x in high],'DIMS',dims,flush=True);report.append({'sign':sign,'P':str(P),'coordinates':{str(q):str(p)for q,p in su.items()},'transformed_relations':[[str(p)for p in row]for row in T.tolist()],'dims':dims,'stages':stages})
Path('work/1290_lambda3_twozero_candidates_report.json').write_text(json.dumps(report,indent=2)+'\n')
