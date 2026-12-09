"""Entire three-mixed graph stratum with at most two active DEF entries."""
import hashlib,json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span import certify_polynomial_span,verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_three_mixed_two_active_excluded'
a,b,c,d=Y;x,y,z=s.symbols('x y z',real=True)
path=ROOT/'certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json'
parent=next(r for r in json.loads(path.read_text())['families'] if r['name']=='three_mixed');loc={'x':x,'y':y,'z':z}
K=s.Matrix([[s.sympify(co,locals=loc).subs(z,0) for co in row] for row in parent['kernel']])
direct=reconstruct_unit_kernel([a*b+c*d,a*c+b*d+x*c*d,a*d+b*c+y*b*d,b*b,c*c,d*d],[x,y],[y])
assert direct['uniform_constraint_rank']==57 and direct['kernel'].cols==9
F=s.QQ.frac_field(x,y);U=DomainMatrix.from_Matrix(direct['kernel']).convert_to(F).to_sparse();V=DomainMatrix.from_Matrix(K).convert_to(F).to_sparse()
assert U.matmul(V.extract(direct['free_rows'],range(9)))==V and K[parent['free_rows'],:]==s.eye(9)
np=native_pfaffians(K,[x,y],[y]);ctx=np['context'];gens=ctx.gens();P=np['SS'];assert np['unit_denominator_exponents']==[0,1]
raw=[(ix,p) for ix,p in np['sources'] if p];sources=[];labels=[]
for degree in range(3):
 for mult in combinations_with_replacement(range(2),degree):
  factor=ctx.constant(1)
  for j in mult:factor*=gens[9+j]
  for ix,p in raw:sources.append(p*factor);labels.append({'Pf8_indices':list(ix),'parameter_multiplier':list(mult)})
targets=[gens[10]*P*gens[j] for j in range(9)];base,*_=ring(list(s.symbols('v:9'))+[x,y],s.QQ)
def poly(p):return base.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
source_QQ=[poly(p) for p in sources];target_QQ=[poly(p) for p in targets];output=ROOT/'certificates'/(SLUG+'_certificate.json')
if output.exists():span=json.loads(output.read_text())['QQ_polynomial_span']
else:
 discovery=ROOT/'work/1828_three_two_active_D2_p1_span.json'
 if discovery.exists():
  rec=json.loads(discovery.read_text());assert rec['modular_members']==list(range(9));span=rec['exact_certificate']
 else:span=certify_polynomial_span(source_QQ,target_QQ,max_primes=24,prefer_sparse=True)
verify_polynomial_span(source_QQ,target_QQ,span)
report={'status':'PASS','scope':'Fermat graph A=B=C=1,D=x,E=y,F=0,all x and all nonzero y. SignedS3 and the ABC block cover every ABC nonzero graph with at most two active DEF entries.',
 'conclusion':'No scalar +/-i,c0 AS-regular targets in this entire stratum.',
 'QQ_polynomial_span':span,'source_labels':labels,'source_count':len(sources),'target_count':9,
 'uniform_constraint_rank':57,'uniform_kernel_dimension':9,'C_unit_denominator_exponents':[0,1],
 'parent_uniform_certificate':str(path.relative_to(ROOT)),'parent_uniform_certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
 'argument':'For Cprime=y*C all nine y*Pprime*v_j are exact QQ[v,x,y] combinations of raw8Pf(Cprime) times degree<=2 parameter monomials. Since y and Pprime must be nonzero,all v_j vanish,contradicting Pprime nonzero. No additional parameter factor has been inverted; x=0 and all exceptional values are included.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Three-active DEF main stratum,other one-point projections and global classification remain open.']}
output.write_text(json.dumps(report,indent=2,default=int)+'\n')
print('PASS entire three-mixed two-active stratum:all9 exact QQ y*P*v identities,ALL x and y nonzero',flush=True)
