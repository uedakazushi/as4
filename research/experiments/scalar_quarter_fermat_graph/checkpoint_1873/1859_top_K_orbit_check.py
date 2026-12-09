import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
a,b,c,d=Y;x,y,z=s.symbols('x y z',real=True);v=s.symbols('v:9');loc={'x':x,'y':y,'z':z};rec=json.load(open('work/1800_three_mixed_compact_unit_data.json'));U=s.Matrix([[s.sympify(co,locals=loc) for co in row] for row in rec['kernel']]);quad=[a*b+c*d,a*c+b*d+x*c*d,a*d+b*c+y*b*d+z*c*d,b*b,c*c,d*d];frame=s.Matrix.hstack(*[tensor_quad(q) for q in quad],*[s.I*q for q in WEDGES]);A=[1,2,3];B=[4,8,12];G=frame[A+B,:];report=[]
for col in range(9):
 C=s.zeros(12)
 for co,(j,k) in zip(U[:,col],PAIRS):C[j,k]=co;C[k,j]=-co
 W=G*C*G.T;top=W[:3,:3]
 zero=lambda M:all(s.cancel(co)==0 for co in M)
 assert zero(W[:3,3:]) and zero(W[3:,:3]);assert zero(top+top.T)
 ratio=s.cancel(W[3,4]/top[0,1]) if top[0,1] else None
 assert zero(W[3:,3:]-s.I*top)
 assert zero(C[:3,:3]-(1+s.I)*top)
 report.append({'basis':col,'top_K_bc':str(s.cancel(top[0,1])),'top_K_bd':str(s.cancel(top[0,2])),'top_K_cd':str(s.cancel(top[1,2]))})
print('TOP_K_MAPPING_PASS C_SSupper3=(1+i)K,diagonal(aT,Ta)=(K,iK),cross0',flush=True)
# Explicit monomial subgroup: each two nonzero skew coordinates has a common vertex.
from itertools import combinations,permutations,product
edges=[(0,1),(0,2),(1,2)];coverage=[]
for support_size in [2,3]:
 for support in combinations(range(3),support_size):
  chosen=None
  for perm in permutations(range(3)):
   images=[tuple(sorted((perm[edges[j][0]],perm[edges[j][1]]))) for j in support]
   if (0,1) in images and (0,2) in images:chosen=list(perm);break
  assert chosen is not None;coverage.append({'nonzero_edges':list(support),'permutation_to_bc_bd_nonzero':chosen})
# a -> a+L(T) cannot affect the a² homogeneous part when no a³/a⁴ words occur.
from itertools import product
for word in product(range(4),repeat=4):
 if word.count(0)>2:continue
 # Substituting a by a + (b+c+d) only decreases the number of a letters;
 # the terms with exactly two a letters are unchanged from the original a² word.
 choices=[(0,1,2,3) if j==0 else (j,) for j in word]
 a2=[w for w in product(*choices) if w.count(0)==2]
 assert a2==([word] if word.count(0)==2 else [])
print('TOP_K_SHEAR_COVARIANCE_AND_TWO_EDGE_ORBIT_COVER_PASS',flush=True)
Path('work/1859_top_K_orbit_check.json').write_text(json.dumps({'status':'PASS','top_K_by_compact_basis':report,'two_edge_orbit_cover':coverage,'scope':'Top coefficient mapping/shear covariance and finite edge support cover ONLY. Complete parameter-frame/cyclic invariance from prior remaining atlas. Partial flags2/3/4 still need permanent strict replay before theorem integration.'},indent=2)+'\n')
