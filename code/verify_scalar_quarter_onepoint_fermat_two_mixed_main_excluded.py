"""Entire remaining two-mixed main chart: global QQ identities and one monomial Pfaffian."""
import hashlib,json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span import certify_polynomial_span,verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_two_mixed_main_excluded'
x,y=s.symbols('x y',real=True);params=[x,y];loc={'x':x,'y':y};F=s.QQ.frac_field(x,y)
parent_path=ROOT/'certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json'
parent=next(r for r in json.loads(parent_path.read_text())['families'] if r['name']=='two_mixed_open')
compact_path=ROOT/'certificates/scalar_quarter_onepoint_fermat_two_mixed_main_kernel.json';compact=json.loads(compact_path.read_text())
assert compact['parent_uniform_certificate_sha256']==hashlib.sha256(parent_path.read_bytes()).hexdigest()
def matrix(rows):return s.Matrix([[s.sympify(co,locals=loc) for co in row] for row in rows])
U=DomainMatrix.from_Matrix(matrix(parent['kernel'])).convert_to(F).to_sparse();K=matrix(compact['kernel']);V=DomainMatrix.from_Matrix(K).convert_to(F).to_sparse()
Q=V.extract(parent['free_rows'],range(9));T=U.extract(compact['free_rows'],range(9))
assert U.matmul(Q)==V and V.extract(compact['free_rows'],range(9)).to_Matrix()==s.eye(9)
assert Q.matmul(T).to_Matrix()==s.eye(9) and T.matmul(Q).to_Matrix()==s.eye(9)
for row in V.to_list():
 for co in row:assert len(co.denom)==1 and next(iter(co.denom))==(0,0)
np=native_pfaffians(K,params,[]);ctx=np['context'];gens=ctx.gens();P=np['SS'];raw=[(ix,p) for ix,p in np['sources'] if p];assert np['unit_denominator_exponents']==[0,0]
sources=[];labels=[]
for degree in range(3):
 for mult in combinations_with_replacement(range(2),degree):
  factor=ctx.constant(1)
  for j in mult:factor*=gens[9+j]
  for ix,p in raw:sources.append(p*factor);labels.append({'Pf8_indices':list(ix),'parameter_multiplier':list(mult)})
forced=[0,1,3,4,5,6];targets=[P*gens[j] for j in forced]
base,*_=ring(list(s.symbols('v:9'))+params,s.QQ)
def poly(p):return base.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
source_QQ=[poly(p) for p in sources];target_QQ=[poly(p) for p in targets];output=ROOT/'certificates'/(SLUG+'_certificate.json')
if output.exists():
 span=json.loads(output.read_text())['QQ_polynomial_span'];verify_polynomial_span(source_QQ,target_QQ,span)
else:
 discovery=ROOT/'work/1833_two_mixed_open_D2_p1_span.json'
 if discovery.exists():
  r=json.loads(discovery.read_text());sp=r['exact_certificate'];indices=[r['modular_members'].index(j) for j in forced];span=dict(sp);span['identities']=[sp['identities'][j] for j in indices];span['target_hashes']=[sp['target_hashes'][j] for j in indices];used={str(t['source']) for identity in span['identities'] for t in identity};span['source_hashes']={j:h for j,h in sp['source_hashes'].items() if j in used};verify_polynomial_span(source_QQ,target_QQ,span)
 else:span=certify_polynomial_span(source_QQ,target_QQ,max_primes=32,prefer_sparse=True)
sub=[ctx.constant(0) if j in forced else g for j,g in enumerate(gens)];restricted_P=P.compose(*sub)
assert restricted_P==gens[2]*(gens[2]**2*gens[9]*gens[10]+gens[2]**2*gens[10]**2+gens[2]*gens[7]*gens[9]+2*gens[2]*gens[7]*gens[10]+gens[7]**2-gens[7]*gens[8])
index=(0,1,2,3,4,5,9,10);restricted_Q=np['pfaffian'](index).compose(*sub);assert restricted_Q==gens[2]**4
report={'status':'PASS','scope':'Entire two-mixed main chart U=[ab+cd,ac+bd+xcd,ad+bd+ycd,bb,cc,dd],ALL x,y without parameter exclusions.',
 'conclusion':'No scalar +/-i,c0 AS-regular targets. Together with prior boundary this excludes the entire exactly-two-nonzero ABC graph locus.',
 'QQ_polynomial_span':span,'source_labels':labels,'forced_coordinates_when_SS_nonzero':forced,
 'restricted_SS':str(restricted_P),'restricted_Pf8_index':list(index),'restricted_Pf8':str(restricted_Q),
 'compact_kernel_input':str(compact_path.relative_to(ROOT)),'compact_kernel_input_sha256':hashlib.sha256(compact_path.read_bytes()).hexdigest(),
 'parent_uniform_certificate':str(parent_path.relative_to(ROOT)),'parent_uniform_certificate_sha256':hashlib.sha256(parent_path.read_bytes()).hexdigest(),
 'uniform_constraint_rank':57,'uniform_kernel_dimension':9,'compact_change_and_inverse_verified_over_QQ_xy':True,
 'argument':'Six P*v_j identities are exactly verified in QQ[v,x,y] using raw8Pf times parameter monomials of degree<=2;no parameter denominator is inverted. P!=0 forces six coordinates to vanish. The displayed restricted8Pf is v2^4,whereas restrictedP is divisible byv2. Hence rank6 and symmetric invertibility cannot coexist for any x,y.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Three-mixed remaining strata,other one-point projections and global classification remain open.']}
output.write_text(json.dumps(report,indent=2,default=int)+'\n')
print('PASS entire two-mixed main chart,ALL x,y:full uniform compact basis,six global QQ identities,restricted Pf=v2^4 and v2 divides SS',flush=True)
