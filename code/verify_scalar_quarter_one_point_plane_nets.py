"""Classify the plane nets of quadrics with a single finite support point; no AS existence claim."""
import json
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_plane_nets'
b,c,d=s.symbols('b c d');A,B,C,D,E,L,X,Z,r,t,u,g=s.symbols('A B C D E L X Z r t u g')
models={
 'fat3':[c*c,c*d,d*d],
 'curv3':[c*c,c*d,b*c+d*d],
 'double_axis':[c*c,d*d,b*c],
 'double_balanced':[c*c,d*d,b*(c+d)],
 'reduced_square':[c*c,b*d,b*c+d*d],
 'reduced_nonsquare':[c*d,b*c+d*d,b*d+c*c]
}
expected={'fat3':[c*c,c*d,d*d],'curv3':[c+d*d,d**3],'double_axis':[c,d*d],'double_balanced':[c+d,d*d],'reduced_square':[c,d],'reduced_nonsquare':[c,d]}
lengths={'fat3':3,'curv3':3,'double_axis':2,'double_balanced':2,'reduced_square':1,'reduced_nonsquare':1}
monoms=[b*b,b*c,b*d,c*c,c*d,d*d]
for name,qs in models.items():
 M=s.Matrix([[s.Poly(q,b,c,d).coeff_monomial(m)for q in qs]for m in monoms]);assert M.rank()==3
 gb=s.groebner([q.subs(b,1)for q in qs],c,d);assert [p.as_expr()for p in gb.polys]==expected[name]
 infinity=s.groebner([q.subs(b,0)for q in qs],c,d);assert infinity.reduce(c*c)[1]==0 and infinity.reduce(d*d)[1]==0
 # Every square in a net vanishes at b, so its linear factor belongs to <c,d>.
 square=s.Matrix([0,0,0,r*r,2*r*t,t*t]);conditions=[s.factor((ell.T*square)[0])for ell in M.T.nullspace()];conditions=[q for q in conditions if q!=0]
 expected_square={'fat3':[],'curv3':[t*t],'double_axis':[r*t],'double_balanced':[r*t],'reduced_square':[r*t,t*t],'reduced_nonsquare':[r*r,t*t]}[name]
 GG=s.groebner(conditions,r,t);HH=s.groebner(expected_square,r,t);assert [p.as_expr()for p in GG.polys]==[p.as_expr()for p in HH.polys], (name,GG,HH)
# Rank one onto b<c,d>, with a regular binary pencil: remove the remaining cd coefficient.
q=b*(r*c+t*d)+u*c*d
q1=s.expand(q.subs(b,b-u*d/r)-b*(r*c+t*d));assert s.cancel(q1+u*t*d*d/r)==0
q2=s.expand(q.subs({r:0,b:b-u*c/t},simultaneous=True)-b*t*d);assert q2==0
# A single nonzero coefficient is the axis orbit; two nonzero coefficients give the balanced orbit.
assert s.cancel((b*(r*c+t*d)).subs({c:c/r,d:d/t},simultaneous=True)-b*(c+d))==0
# A common-factor binary pencil forces the b-linear direction to be c.
qs=[c*c,c*d,b*(r*c+t*d)+A*d*d]
assert all(s.cancel(q.subs({b:-A/t,c:0,d:1},simultaneous=True))==0 for q in qs)
assert all(s.expand(q.subs(c,0))==0 for q in [c*c,c*d,b*c])
# Rank two with a square-free binary kernel: remove the two diagonal corrections.
qs=[c*d,b*c+A*c*c+B*d*d,b*d+C*c*c+D*d*d]
changed=[s.expand(q.subs(b,b-A*c-D*d))for q in qs]
assert changed==[c*d,s.expand(b*c+B*d*d-D*c*d),s.expand(b*d+C*c*c-A*c*d)]
assert [q.subs({B:0,b:0,c:0,d:1},simultaneous=True)for q in [c*d,b*c+B*d*d,b*d+C*c*c]]==[0]*3
assert [q.subs({C:0,b:0,c:1,d:0},simultaneous=True)for q in [c*d,b*c+B*d*d,b*d+C*c*c]]==[0]*3
# Set d-scale=1, c-scale=g, b-scale=C*g², with g³=B/C.
assert s.cancel((b*c+B*d*d).subs({b:C*g*g*b,c:g*c,B:C*g**3},simultaneous=True)/(C*g**3)-(b*c+d*d))==0
assert s.cancel((b*d+C*c*c).subs({b:C*g*g*b,c:g*c},simultaneous=True)/(C*g*g)-(b*d+c*c))==0
# Rank two with a square binary kernel.
qs=[c*c,b*c+A*c*d+B*d*d,b*d+C*c*d+D*d*d]
ch=[s.expand(q.subs(b,b-C*c-A*d))for q in qs]
assert ch==[c*c,s.expand(b*c+B*d*d-C*c*c),s.expand(b*d+(D-A)*d*d)]
assert [q.subs({B:0,b:-E,c:0,d:1},simultaneous=True)for q in [c*c,b*c+B*d*d,b*d+E*d*d]]==[0]*3
kk=2*L*(E-B*L);sub={b:b-2*B*L*d-kk*c,d:d+L*c}
f=s.expand((b*c+B*d*d).subs(sub,simultaneous=True));h=s.expand((b*d+E*d*d).subs(sub,simultaneous=True)-L*f)
assert s.expand(f-(b*c+B*d*d)-(B*L*L-kk)*c*c)==0
remainder=s.expand(h-(b*d+(E-3*B*L)*d*d))
assert s.expand(remainder-s.Poly(remainder,b,c,d).coeff_monomial(c*c)*c*c)==0
assert s.cancel((E-3*B*L).subs(L,E/(3*B)))==0
# The two length-two nets are separated by the position of their tangent linear form relative to the two square factors.
assert [s.diff(q,c).subs({b:1,c:0,d:0})for q in models['double_axis']]==[0,0,1]
assert [s.diff(q,d).subs({b:1,c:0,d:0})for q in models['double_axis']]==[0,0,0]
assert [s.diff(q,c).subs({b:1,c:0,d:0})for q in models['double_balanced']]==[0,0,1]
assert [s.diff(q,d).subs({b:1,c:0,d:0})for q in models['double_balanced']]==[0,0,1]
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Three-dimensional spaces of plane quadrics whose base scheme is finite with exactly one reduced support point.','conclusion':'Exactly six projective orbits:fat3,curv3,double_axis,double_balanced,reduced_square,reduced_nonsquare.','models':{name:list(map(str,qs))for name,qs in models.items()},'local_lengths':lengths,'exact_checks':['All six local Groebner bases and absence of points at infinity.','Square loci and the two length-two tangent positions.','All graph shears,nonzero normalizations and forbidden-extra-point formulas used in the exhaustive rank stratification.'],'limitations':['This classifies plane nets only,not their four-variable lifts or AS regular algebras.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: six one-support plane nets')
