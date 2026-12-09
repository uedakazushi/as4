"""All coordinate axes of the two-mixed main chart, by exact QQ identities."""
import hashlib,json
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span import certify_polynomial_span,verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_two_mixed_axes_excluded'
a,b,c,d=Y;x,y=s.symbols('x y',real=True)
parent_path=ROOT/'certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json'
parent=next(r for r in json.loads(parent_path.read_text())['families'] if r['name']=='two_mixed_open')
K=s.Matrix([[s.sympify(co,locals={'x':x,'y':y}).subs(x,0) for co in row] for row in parent['kernel']])
direct=reconstruct_unit_kernel([a*b+c*d,a*c+b*d,a*d+b*d+y*c*d,b*b,c*c,d*d],[y],[])
assert direct['uniform_constraint_rank']==57 and direct['kernel'].cols==9
F=s.QQ.frac_field(y);U=DomainMatrix.from_Matrix(direct['kernel']).convert_to(F).to_sparse();V=DomainMatrix.from_Matrix(K).convert_to(F).to_sparse()
assert U.matmul(V.extract(direct['free_rows'],range(9)))==V and K[parent['free_rows'],:]==s.eye(9)
np=native_pfaffians(K,[y],[]);ctx=np['context'];gens=ctx.gens();P=np['SS'];assert np['unit_denominator_exponents']==[0]
raw=[(ix,p) for ix,p in np['sources'] if p];sources=[];labels=[]
for degree in range(3):
 for ix,p in raw:sources.append(p*gens[9]**degree);labels.append({'Pf8_indices':list(ix),'parameter_power':degree})
forced=[0,2,3,4,5,7,8];targets=[P*gens[j] for j in forced]
base,*_=ring(list(s.symbols('v:9'))+[y],s.QQ)
def poly(p):return base.from_dict({m:s.QQ.convert(c) for m,c in p.to_dict().items()})
source_QQ=[poly(p) for p in sources];target_QQ=[poly(p) for p in targets]
output=ROOT/'certificates'/(SLUG+'_certificate.json')
if output.exists():
 previous=json.loads(output.read_text());span=previous['zero_D_QQ_polynomial_span'];verify_polynomial_span(source_QQ,target_QQ,span)
else:span=certify_polynomial_span(source_QQ,target_QQ,max_primes=12)
sub=[ctx.constant(0) if j in forced else g for j,g in enumerate(gens)]
restricted_P=P.compose(*sub);assert restricted_P==-8*gens[1]*gens[6]**2*gens[9]
index=(0,1,2,3,4,5,9,10);restricted_Q=np['pfaffian'](index).compose(*sub);assert restricted_Q==16*gens[6]**4
refs={}
for slug in ['scalar_quarter_onepoint_fermat_two_mixed_zero_F_excluded','scalar_quarter_onepoint_fermat_two_mixed_boundary_excluded','scalar_quarter_onepoint_fermat_remaining_atlas']:
 path=ROOT/'certificates'/(slug+'_certificate.json');assert json.loads(path.read_text())['status']=='PASS';refs[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
report={'status':'PASS','scope':'Two-mixed main chart x*y=0,all axis values,including origin. Together with prior boundary and signedS3 this excludes every exactly-two-nonzero ABC graph with at most two nonzero DEF entries.',
 'conclusion':'No scalar +/-i,c0 AS-regular targets in these boundary strata.',
 'zero_D_QQ_polynomial_span':span,'source_labels':labels,'source_count':len(sources),'forced_coordinates_when_SS_nonzero':forced,
 'restricted_SS':str(restricted_P),'restricted_Pf8_index':list(index),'restricted_Pf8':str(restricted_Q),
 'uniform_constraint_rank':57,'uniform_kernel_dimension':9,'parameter_denominators_cleared':[],
 'argument':'All seven P*v_j are QQ[v,y] linear combinations of raw eight-Pfaffians multiplied only by1,y,y^2;every identity is exactly replayed. With P!=0 the seven coordinates vanish. The displayed restricted Pfaffian forces v6=0 and hence P=0,contradiction,for ALL y including zero. Other axis is covered by the zero-F certificate.',
 'certificate_dependencies':refs,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Two-mixed main chart x*y nonzero,remaining three-mixed strata,other one-point projections and global classification remain open.']}
output.write_text(json.dumps(report,indent=2,default=int)+'\n')
print('PASS all two-mixed main coordinate axes:seven global QQ identities,quartic16v6^4,and full zero-F certificate',flush=True)
