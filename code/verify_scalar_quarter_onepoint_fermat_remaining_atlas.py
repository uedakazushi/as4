"""Uniform remaining Fermat-net graph atlas; no AS-regularity conclusion is asserted."""
import hashlib,json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_remaining_atlas'
a,b,c,d=Y;A,B,C,D,E,F=s.symbols('A B C D E F');quad=lambda A,B,C,D,E,F:[a*b+A*c*d,a*c+B*b*d+D*c*d,a*d+C*b*c+E*b*d+F*c*d,b*b,c*c,d*d]
source=quad(A,B,C,D,E,F)
# Two generating permutations with explicit compensating a-translations.
for substitution,target in [({a:a-D*d,b:c,c:b,d:d},quad(B,A,C,-D,F,E)),({a:a-E*b,b:b,c:d,d:c},quad(A,C,B,F,-E,D))]:
 transformed=[s.expand(q.subs(substitution,simultaneous=True)) for q in source]
 mons=[a*a,a*b,a*c,a*d,b*b,b*c,b*d,c*c,c*d,d*d]
 matrix=lambda qs:s.Matrix([[s.Poly(q,a,b,c,d).coeff_monomial(m) for q in qs] for m in mons])
 L=matrix(target);R=matrix(transformed);rows=list(L.T.rref()[1]);assert (R-L*L[rows,:].inv()*R[rows,:]).applyfunc(s.expand)==s.zeros(10,6)
 # The ambient transformations have determinant -1, including all a-translations.
 J=s.Matrix([[s.diff(substitution[v],w) for w in Y] for v in Y]);assert J.det()==-1
assert s.Matrix([[-1,1,1],[1,-1,1],[1,1,-1]]).det()==4
assert s.Matrix([[-1,1,1],[1,-1,1],[1,0,0]]).det()==2
x,y,z=s.symbols('x y z',real=True)
cases=[('two_mixed_boundary',[x],[x],quad(1,1,0,x,0,0)),('two_mixed_open',[x,y],[],quad(1,1,0,x,1,y)),('three_mixed',[x,y,z],[y],quad(1,1,1,x,y,z))]
families=[]
for name,parameters,units,quadrics in cases:
 data=reconstruct_unit_kernel(quadrics,parameters,units)
 assert data['uniform_constraint_rank']==57 and data['kernel'].cols==9
 encoded=[[str(co) for co in row] for row in data['kernel'].tolist()]
 back=s.Matrix([[s.sympify(co,locals={str(p):p for p in parameters}) for co in row] for row in encoded]);assert (back-data['kernel']).applyfunc(s.cancel)==s.zeros(66,9)
 families.append({'name':name,'parameters':list(map(str,parameters)),'inverted_parameters':list(map(str,units)),'quadrics':list(map(str,quadrics)),'uniform_constraint_rank':57,'kernel_dimension':9,'unit_pivot_columns':data['unit_pivot_columns'],'free_rows':data['free_rows'],'kernel':encoded})
 print(name,'uniform full kernel9 PASS',flush=True)
refs={}
for slug in ['scalar_quarter_onepoint_fermat_graph_blocks_excluded','scalar_quarter_onepoint_fermat_one_mixed_excluded']:
 path=ROOT/'certificates'/(slug+'_certificate.json');assert json.loads(path.read_text())['status']=='PASS';refs[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
report={'status':'PASS','scope':'Remaining fixed-Fermat-net one-point projection candidates,after the already proved graph-block and one-mixed exclusions.',
 'conclusion':'Every remaining regular target lies in one of the three displayed complete nine-dimensional cyclic kernels. No rank-six/AS-regularity or exclusion assertion is made about these kernels.',
 'signed_permutations':'bc:(A,B,C,D,E,F)->(B,A,C,-D,F,E);cd:(A,C,B,F,-E,D),with explicit a-translations',
 'torus_character_determinants':{'ABC':4,'ABE':2},'families':families,'certificate_dependencies':refs,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Rank-six conditions and regularity of all three displayed families remain unresolved;other one-point projections,empty/two-point bases and the global goal remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS entire remaining Fermat graph atlas: two parameters plus boundary curve and three parameters;all uniform kernels without hidden rank boundaries',flush=True)
