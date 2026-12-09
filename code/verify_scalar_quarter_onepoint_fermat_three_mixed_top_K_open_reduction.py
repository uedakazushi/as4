"""All remaining rank-six candidate orbits meet v0=1,v1!=0; no exclusion of that open chart is asserted."""
import hashlib,json
from pathlib import Path
from itertools import product,permutations,combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_primitive_schur_chart import primitive_schur_script
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_onepoint_fermat_three_mixed_top_K_open_reduction'
a,b,c,d=Y;x,y,z=s.symbols('x y z',real=True);loc={'x':x,'y':y,'z':z};F=s.QQ.frac_field(x,y,z)
parent_path=ROOT/'certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json';parent=next(r for r in json.loads(parent_path.read_text())['families'] if r['name']=='three_mixed');compact_path=ROOT/'certificates/scalar_quarter_onepoint_fermat_three_mixed_top_K_kernel.json';compact=json.loads(compact_path.read_text());assert compact['parent_uniform_certificate_sha256']==hashlib.sha256(parent_path.read_bytes()).hexdigest()
def mat(rows):return s.Matrix([[s.sympify(co,locals=loc) for co in row] for row in rows])
U=DomainMatrix.from_Matrix(mat(parent['kernel'])).convert_to(F).to_sparse();K=mat(compact['kernel']);V=DomainMatrix.from_Matrix(K).convert_to(F).to_sparse();Q=V.extract(parent['free_rows'],range(9));T=U.extract(compact['free_rows'],range(9));assert U.matmul(Q)==V and V.extract(compact['free_rows'],range(9)).to_Matrix()==s.eye(9);assert Q.matmul(T).to_Matrix()==s.eye(9) and T.matmul(Q).to_Matrix()==s.eye(9)
for row in V.to_list():
 for co in row:assert len(co.denom)==1 and all(not e or j==1 for j,e in enumerate(next(iter(co.denom))))
quad=[a*b+c*d,a*c+b*d+x*c*d,a*d+b*c+y*b*d+z*c*d,b*b,c*c,d*d];frame=s.Matrix.hstack(*[tensor_quad(q) for q in quad],*[s.I*q for q in WEDGES]);G=frame[[1,2,3,4,8,12],:];top_records=[]
def zero(M):return all(s.cancel(co)==0 for co in M)
for col in range(9):
 C=s.zeros(12)
 for co,(j,k) in zip(K[:,col],PAIRS):C[j,k]=co;C[k,j]=-co
 W=G*C*G.T;top=W[:3,:3];assert zero(W[:3,3:]) and zero(W[3:,:3]);assert zero(top+top.T) and zero(W[3:,3:]-s.I*top);assert zero(C[:3,:3]-(1+s.I)*top)
 assert s.cancel(x*top[0,1]+z*top[0,2]+y*top[1,2])==0
 assert C[0,1]==int(col==0) and C[0,2]==int(col==1)
 top_records.append([str(s.cancel(top[0,1])),str(s.cancel(top[0,2])),str(s.cancel(top[1,2]))])
# Exhaust the finite nonzero-edge supports after the skew relation excludes single-edge supports.
edges=[(0,1),(0,2),(1,2)];edge_cover=[]
for size in [2,3]:
 for support in combinations(range(3),size):
  perm=next(p for p in permutations(range(3)) if {(0,1),(0,2)}<={tuple(sorted((p[edges[j][0]],p[edges[j][1]]))) for j in support})
  edge_cover.append({'support':list(support),'permutation':list(perm)})
# Every cyclic word with >=3 a letters has cyclically adjacent aa,whose coefficient is zero.
for word in product(range(4),repeat=4):
 if word.count(0)>=3:assert any(word[j]==word[(j+1)%4]==0 for j in range(4))
 if word.count(0)<=2:
  choices=[(0,1,2,3) if j==0 else (j,) for j in word];a2=[w for w in product(*choices) if w.count(0)==2];assert a2==([word] if word.count(0)==2 else [])
exponents=[]
for col in range(9):
 values=[F.from_sympy(K[j,col]) for j in range(66)];e=max(next(iter(c.denom))[1] for c in values);exponents.append(int(e))
 for row in range(66):K[row,col]=s.cancel(K[row,col]*y**e)
assert exponents==[2,2,2,2,2,2,2,1,1]
native=native_pfaffians(K,[x,y,z],[]);ctx=native['context'];gens=ctx.gens();assert native['unit_denominator_exponents']==[0,0,0]
assert all(any(mon[j] for j in [0,1,2,3,4]) for mon in native['SS'].to_dict())
sub=[ctx.constant(1) if j==0 else g for j,g in enumerate(gens)]
pivot4=native['pfaffian']((0,1,6,7)).compose(*sub);assert pivot4==-gens[10]**4/2
charts=[]
for one in [2,3,4]:
 script,meta=primitive_schur_script(native,zero=list(range(one)),one=one,marker='TOP_K_ZERO_EXCLUDED_UNIT_PASS');record=replay(script,'zero_top_flag_'+str(one),SLUG,'TOP_K_ZERO_EXCLUDED_UNIT_PASS',timeout=120);charts.append(dict(meta,strict_QQ_unit=record))
report={'status':'PASS','scope':'All six Fermat graph coefficients nonzero,ABC normalized1,DEF=(x,y,z),xyz nonzero. Every rank6/SS-invertible candidate orbit meets normalized compact v0=1,v1 nonzero.',
 'conclusion':'Necessary open-chart reduction ONLY; existence/exclusion/regularity on that open chart remains unresolved.',
 'compact_kernel_input':str(compact_path.relative_to(ROOT)),'compact_kernel_input_sha256':hashlib.sha256(compact_path.read_bytes()).hexdigest(),'parent_uniform_certificate_sha256':hashlib.sha256(parent_path.read_bytes()).hexdigest(),
 'uniform_full_kernel_dimension':9,'unit_column_y_exponents':exponents,'top_K_by_unscaled_basis':top_records,
 'top_mapping':'C_SSupper3=(1+i)K;physical(aT,Ta)block=diag(K,iK);cross0',
 'top_skew_relation':'x*K_bc+z*K_bd+y*K_cd=0','K_zero_excluded_by_complete_projective_flags':charts,
 'fixed_four_pivot_on_normalized_chart':{'indices':[0,1,6,7],'Pfaffian':str(pivot4),'known_unit':True},
 'finite_edge_support_cover':edge_cover,'shear_top_invariance':'No a^3/a^4 terms;substitutiona->a+L neverchangesa²top.',
 'argument':'Three strict QQ flags excludeK=0. The displayed relation with xyznonzero forces at least two skew edges nonzero. SignedS3/shears preserveparameter scope andtop edge support;puttheircommonvertexatb. Then v0,v1 nonzero;potentialscalarnormalizesv0=1.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['The resulting one open chart,the other one-point projections and global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=int)+'\n');print('PASS all remaining rank6 candidate orbits reduce to ONE open v0=1,v1!=0:full basis,top mapping/skew relation,three strictQQ flags,S3/shear support cover',flush=True)
