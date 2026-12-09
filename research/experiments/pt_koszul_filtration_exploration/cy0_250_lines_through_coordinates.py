import sys,json,itertools,sympy as s
sys.path.insert(0,'code')
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
la,x,g,U,Km,A,B,C,J,D,R=setup();y,z,t=s.symbols('y z t');report={}
for label,values in [('P',normal(la,s.Integer(2),x,g,1)),('T',normals(la,x,g,1))]:
 RR=R.subs(values,simultaneous=True).subs(la,2).applyfunc(s.cancel)
 out=[]
 for axis in range(4):
  M=RR[4*axis:4*axis+4,:]
  Q=s.Matrix.hstack(*M.nullspace());assert Q.shape==(6,3)
  vv=iter([y,z,t]);v=[0 if j==axis else next(vv) for j in range(4)]
  prod=s.Matrix([[sum(v[i]*RR[4*i+j,k] for i in range(4)) for k in range(6)] for j in range(4)])*Q
  minors=[s.factor(prod[list(inds),:].det(),extension=s.I) for inds in itertools.combinations(range(4),3)]
  G=s.groebner(minors,y,z,t,domain=s.QQ_I,order='grevlex')
  print(label,'AXIS',axis,'GB',[s.factor(e,extension=s.I) for e in G],flush=True)
  out.append({'axis':axis,'variables':list(map(str,[y,z,t])),'basis':list(map(str,G))})
 report[label]=out
json.dump(report,open('work/250_lines_through_coordinates.json','w'),indent=2)
