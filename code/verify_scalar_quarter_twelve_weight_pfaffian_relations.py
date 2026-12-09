import sympy as s,json,time
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
start=time.monotonic()
ROOT=Path(__file__).resolve().parents[1];D=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);indices=[4,5,8,10,11,14,0,1,2,9,12,13,15,16];symbols=s.symbols(' '.join('z'+str(j)for j in indices));RR,*gens=ring(list(symbols),s.QQ);z=[s.Integer(0)]*18
for j,v in zip(indices,symbols):z[j]=v
for j in[3,6,7,17]:z[j]=s.Integer(1)
C=[[RR.zero for j in range(12)]for i in range(12)]
for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a][b]=RR.from_expr(v);C[b][a]=-C[a][b]
@lru_cache(None)
def pf(ix):
 if not ix:return RR.one
 return sum(((-1)**(k+1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),RR.zero)
def fmt(poly):
 parts=[]
 for mon,co in poly.terms():
  term=str(co);term+=''.join('*'+str(v)+('^'+str(n)if n>1 else'')for v,n in zip(symbols,mon)if n);parts.append(term)
 return'+'.join(parts).replace('+-','-')or'0'
polys=[];seen=set()
for ix in combinations(range(12),8):
 pp=pf(ix)
 if pp:
  pp=pp.monic();key=tuple(pp.terms())
  if key not in seen:polys.append(pp);seen.add(key)
assert len(polys)==495
assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in[3,6,7,17]]).det()!=0
p=pf(tuple(range(6)))
proof=json.loads((ROOT/'research_inputs/scalar_quarter_twelve_weight_pfaffian_cubics.json').read_text())
for rec in proof:
 target=RR.from_expr(s.sympify(rec['polynomial'].replace('^','**'),locals=dict(zip(map(str,symbols),symbols))))
 actual=sum((s.QQ.from_sympy(s.Rational(co))*polys[j]for j,co in rec['coefficients']),RR.zero)
 assert actual==target and max(map(sum,target))==3
# A known proper rank-six point verifies all495 generators over QQ.
values={4:0,5:2,8:0,10:0,11:2,14:1,0:s.Rational(9,2),1:4,2:-4,9:-s.Rational(1,2),12:2,13:0,15:2,16:0};vals=[s.QQ.from_sympy(s.sympify(values[j]))for j in indices]
def evaluate(pp):return sum((co*s.prod(v**n for v,n in zip(vals,mon))for mon,co in pp.terms()),s.QQ.zero)
assert all(evaluate(pp)==0 for pp in polys)and evaluate(p)==10
report={'status':'PASS','full_rank_condition_generators':495,'rational_cubic_necessary_relations':len(proof),'control':'All495 vanish at the exact ten-support point u=1; Pfaffian=10.','scope':'Normalized four repeated coefficients z3,z6,z7,z17=1. These nonzero weights are independent and cover the full twelve-support torus.','limitations':['This verifies necessary equations and six expanded rational identities only.','A unit ideal modulo1009 does not prove characteristic-zero exclusion.','The rational full-support unit certificate remains unproved.']}
(ROOT/'certificates/scalar_quarter_twelve_weight_pfaffian_relations_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: all495 rank Pfaffians, six exact cubic derivations, and rational proper-point control; no characteristic-zero exclusion asserted')
