"""Exploration only: exact point schemes at two rational specializations."""
import sys,json,itertools,sympy as s
sys.path.insert(0,'code')
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
la,x,g,U,Km,A,B,C,J,D,R=setup();vv=s.symbols('a b c d');rows={}
for label,values in [('P',normal(la,s.Integer(2),x,g,1)),('T',normals(la,x,g,1))]:
 RR=R.subs(values,simultaneous=True).subs(la,2).applyfunc(s.cancel)
 M=s.Matrix([[sum(vv[i]*RR[4*i+j,k] for i in range(4)) for j in range(4)] for k in range(6)])
 allminors=[s.factor(M[list(indices),:].det(method='domain-ge')) for indices in itertools.combinations(range(6),4)]
 report=[]
 for first in range(4):
  sub={vv[j]:0 for j in range(first)};sub[vv[first]]=1
  variables=list(vv[first+1:]);polys=[s.expand(e.subs(sub)) for e in allminors]
  if variables:
   G=s.groebner(polys,*variables,domain=s.QQ_I,order='grevlex')
   dim0=G.is_zero_dimensional
   print(label,'GRE V BASIS',first,len(G),flush=True)
   LL=s.groebner(list(G),*variables,domain=s.QQ_I,order='lex') if dim0 else G
   print(label,'CHART',first,'DIM0',dim0,'BASIS',[s.factor(e,extension=s.I) for e in LL],flush=True)
   entry={'chart':first,'dimension_zero':dim0,'basis':list(map(str,LL))}
  else:entry={'chart':first,'point_present':all(e==0 for e in polys)};print(label,entry,flush=True)
  report.append(entry)
 rows[label]=report
json.dump(rows,open('work/249_point_schemes.json','w'),indent=2)
