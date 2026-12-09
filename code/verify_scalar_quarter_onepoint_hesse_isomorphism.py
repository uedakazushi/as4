"""Exhaust all projectivities of the nine inflection points and all parameter stabilizers."""
import sympy as s,json
from pathlib import Path
import hashlib
ROOT=Path(__file__).resolve().parents[1]
SLUG="scalar_quarter_onepoint_hesse_isomorphism"
from itertools import product,permutations,combinations
K=s.QQ.algebraic_field((-1+s.sqrt(-3))/2);xi=K.unit;o,z=K.one,K.zero
assert xi**2+xi+o==z
I=(o,z,z,z,o,z,z,z,o)
def mm(A,B):return tuple(sum((A[3*j+k]*B[3*k+l] for k in range(3)),z) for j in range(3) for l in range(3))
def mv(A,v):return tuple(sum((A[3*j+k]*v[k] for k in range(3)),z) for j in range(3))
def det(A):return sum(((-1 if ((j-k)*(k-l)*(j-l))>0 else 1)*A[j]*A[3+k]*A[6+l] for j,k,l in permutations(range(3))),z)
def normalize(A):
 c=next(x for x in A if x!=z);return tuple(x/c for x in A)
def inv(A):
 aug=[[A[3*j+k] for k in range(3)]+[o if j==k else z for k in range(3)] for j in range(3)]
 for j in range(3):
  pivot=next(k for k in range(j,3) if aug[k][j]!=z);aug[j],aug[pivot]=aug[pivot],aug[j];r=aug[j][j];aug[j]=[x/r for x in aug[j]]
  for k in range(3):
   if k!=j:
    r=aug[k][j];aug[k]=[x-r*y for x,y in zip(aug[k],aug[j])]
 return tuple(x for row in aug for x in row[3:])
D=(o,z,z,z,o,z,z,z,xi);F=(o,o,o,o,xi,xi**2,o,xi**2,xi)
group={I};queue=[I]
for A in queue:
 for B in [D,F]:
  C=normalize(mm(A,B))
  if C not in group:group.add(C);queue.append(C)
 assert len(group)<=1000
print('Hessian group',len(group),flush=True);assert len(group)==216
points=[(o,-xi**j,z) for j in range(3)]+[(o,z,-xi**j) for j in range(3)]+[(z,o,-xi**j) for j in range(3)]
points=[normalize(p) for p in points];Pset=set(points)
assert all({normalize(mv(g,p)) for p in points}==Pset for g in group)
# Exhaust every projectivity preserving the nine inflection points, via one frame.
frame=(0,1,3,4)
def colmat(cols):return tuple(cols[k][j] for j in range(3) for k in range(3))
def frame_matrix(ps):
 A=colmat(ps[:3])
 try:co=mv(inv(A),ps[3])
 except (StopIteration,ZeroDivisionError):return None
 if any(x==z for x in co):return None
 return tuple(A[3*j+k]*co[k] for j in range(3) for k in range(3))
source=frame_matrix([points[j] for j in frame]);assert source
sourceinv=inv(source);exhaust=set();framecount=0
for target in permutations(points,4):
 B=frame_matrix(target)
 if B is None:continue
 framecount+=1;A=normalize(mm(B,sourceinv))
 if {normalize(mv(A,p)) for p in points}==Pset:exhaust.add(A)
print('full projectivity exhaustion',framecount,len(exhaust),flush=True);assert exhaust==group
cyclic=[(0,1,2),(1,2,0),(2,0,1)];anticyclic=[(0,2,1),(2,1,0),(1,0,2)]
def cubic_coeff(g,out):
 x,y,w=out
 return (sum((g[3*x+j]*g[3*y+k]*g[3*w+l] for j,k,l in cyclic),z),sum((g[3*x+j]*g[3*y+k]*g[3*w+l] for j,k,l in anticyclic),z),sum((g[3*x+j]*g[3*y+j]*g[3*w+j] for j in range(3)),z))
def action(g):return normalize(cubic_coeff(g,(0,1,2))+cubic_coeff(g,(0,2,1))+cubic_coeff(g,(0,0,0)))
actions={action(g) for g in group};print('parameter group',len(actions),flush=True);assert len(actions)==24
assert sum(1 for g in group if action(g)==I)==9
Aaction=action(D);Baction=action(F)
print('D action',[str(K.to_sympy(x)) for x in Aaction],flush=True);print('F action',[str(K.to_sympy(x)) for x in Baction],flush=True)
# Full cubic tensor verifies each of the 216 lifts; not just three selected coefficients.
for g in group:
 act=action(g);raw=cubic_coeff(g,(0,1,2))+cubic_coeff(g,(0,2,1))+cubic_coeff(g,(0,0,0));scalar=next(x for x in raw if x!=z)
 for out in product(range(3),repeat=3):
  actual=cubic_coeff(g,out)
  expected=raw[:3] if out in cyclic else raw[3:6] if out in anticyclic else raw[6:] if len(set(out))==1 else (z,z,z)
  assert actual==expected

def encode(x):return [str(t) for t in x.to_list()]
# The archived certificate numbers the fibers by these representatives in
# the breadth-first D,F enumeration above. Check the full independently
# computed action set before using that historical order for serialization.
representative_indices = (
    7, 1, 27, 36, 14, 19, 10, 11, 16, 21, 17, 2,
    22, 26, 5, 15, 6, 4, 9, 30, 3, 0, 8, 13,
)
ordered_actions = [action(queue[index]) for index in representative_indices]
assert len(ordered_actions) == len(actions) and set(ordered_actions) == actions
report={'status':'PASS','projective_Hessian_order':216,'parameter_action_order':24,'kernel_order':9,'candidate_ordered_frames':framecount,'all_projectivities_exhausted':True,'matrix_field':'QQ[xi]/(xi^2+xi+1)','lift_matrices':[[encode(x) for x in g] for g in queue],'parameter_actions':[[encode(x) for x in g] for g in ordered_actions]}
group_report=report

p,q,h=s.symbols('p q h');X=s.Matrix([p,q,1]);smooth=(p+q)**3+1;T=8*p**6+20*p**3-1
orders={}; records=[];fours=[]
for g in ordered_actions:
 power=I
 for order in range(1,25):
  power=normalize(mm(power,g))
  if power==I:break
 orders[order]=orders.get(order,0)+1
 if order==1:continue
 M=s.Matrix(3,3,[K.to_sympy(x) for x in g]);Y=M*X
 pol=[s.expand(Y[j]*X[k]-Y[k]*X[j]) for j,k in combinations(range(3),2)]
 G=s.groebner(pol+[h*smooth-1],h,q,p,domain=K)
 if order==2:
  assert G.reduce(p-q)[1]==0; assert all(s.expand(t.subs(q,p))==0 for t in pol)
 elif order in [3,6]:
  assert G.reduce(p-q)[1]==0;assert G.reduce(p*(p**3-1))[1]==0
 elif order==4:
  assert G.reduce(p-q)[1]==0;assert G.reduce(T)[1]==0
  elim=[t.as_expr() for t in G.polys if not(t.as_expr().free_symbols&{h,q})]
  assert len(elim)==1 and s.degree(elim[0],p)==2
  fours.append(s.Poly(elim[0],p,domain=K).monic())
 else:raise AssertionError(order)
 records.append({'order':order,'basis':[str(t.as_expr()) for t in G.polys]})
unique=[]
for f in fours:
 if f not in unique:unique.append(f)
assert len(unique)==3
for f,g in combinations(unique,2):assert s.gcd(f,g).degree()==0
prod=s.Poly(1,p,domain=K)
for f in unique:prod*=f
assert prod.monic()==s.Poly(T,p,domain=K).monic()
print('orders',orders,'three disjoint exceptional quadratics PASS',flush=True)
# Parameter kernel is C3^2, with the full projective Aut preimages orders9/18/36.
kernel=[g for g in group if action(g)==I];assert len(kernel)==9
assert all(normalize(mm(A,B))==normalize(mm(B,A)) for A in kernel for B in kernel)
assert all(normalize(mm(mm(A,A),A))==I for A in kernel)
for lift,m in [(I,1),(normalize(mm(F,F)),2),(normalize(F),4)]:
 generated=set(kernel);todo=list(kernel)
 for A in todo:
  C=normalize(mm(A,lift))
  if C not in generated:generated.add(C);todo.append(C)
 assert len(generated)==9*m
 # Its displayed complement has exactly order m in PGL3.
 powr=I
 for k in range(1,m+1):
  powr=normalize(mm(powr,lift));assert (powr==I)==(k==m)
print('Aut component groups C3^2 semidirect C_m, m1/2/4 PASS',flush=True)
report={'status':'PASS','parameter_group_element_orders':orders,'exceptional_sextic':'p=q and 8*p^6+20*p^3-1=0','all_regular_stabilizers':'1 if p!=q;2 if p=q and sextic!=0;4 if p=q and sextic=0','component_orders':[9,18,36],'fixed_loci':records};stabilizer_report=report


assert normalize((xi,xi**2,o,xi**2,xi,o,o,o,o)) in actions
# All affine parameter normalizations are defined throughout the smooth-cubic locus.
for g in actions:
    assert g[6]==g[7]
    if g[6]==z: assert g[8]!=z
    else: assert (-g[8]/g[6])**3+o==z
# The kernel has the stated Heisenberg lifts; this also checks its nontrivial central commutator.
P=(z,z,o,o,z,z,z,o,z);J=(o,z,z,z,xi,z,z,z,xi**2)
assert normalize(P) in kernel and normalize(J) in kernel
comm=mm(mm(mm(J,P),inv(J)),inv(P));assert comm in [tuple(xi**k*x for x in I) for k in [1,2]]
family_path=ROOT/'certificates/scalar_quarter_onepoint_hesse_family_certificate.json'
family=json.loads(family_path.read_text());assert family['status']=='PASS'
report={'status':'PASS','scope':'Full graded isomorphisms and Aut of the displayed Hesse Sklyanin extension family, all parameter values.',
 'parameter_orbits':'24 projective transformations generated by (p,q)->(xi*p,xi*q) and ((xi*p+xi^2*q+1)/(p+q+1),(xi^2*p+xi*q+1)/(p+q+1))',
 'full_Aut':'diag(A,T*g),A*T!=0,g among 216 displayed projective lifts whose parameter action fixes [p:q:1]',
 'identity_component':'Gm^2','component_group':'(C3 x C3) semidirect C_m; m=1,2,4',
 'm_condition':'m=1 if p!=q; m=2 if p=q and 8*p^6+20*p^3-1!=0; m=4 if p=q and sextic=0',
 'group_enumeration':group_report,'stabilizer_exhaustion':stabilizer_report,
 'family_certificate':str(family_path.relative_to(ROOT)),
 'family_certificate_sha256':hashlib.sha256(family_path.read_bytes()).hexdigest(),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Other one-point projections, global classification and independent audits remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS full Hesse family iso/Aut: 216 projectivities exhausted,24 parameter actions, all 9/18/36 components',flush=True)
