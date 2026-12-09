"""Whole three-mixed Fermat graph locus with only one DEF entry active."""
import hashlib,json
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_pfaffian_unit_residue import certify_pfaffian_nilpotence
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_three_mixed_one_active_excluded'
a,b,c,d=Y;x,y,z=s.symbols('x y z',real=True)
path=ROOT/'certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json'
source=json.loads(path.read_text());parent=next(r for r in source['families'] if r['name']=='three_mixed')
loc={'x':x,'y':y,'z':z}
K=s.Matrix([[s.cancel(s.sympify(c,locals=loc).subs({x:0,z:0})) for c in row] for row in parent['kernel']])
quad=[a*b+c*d,a*c+b*d,a*d+b*c+y*b*d,b*b,c*c,d*d]
direct=reconstruct_unit_kernel(quad,[y],[y]);assert direct['uniform_constraint_rank']==57 and direct['kernel'].cols==9
F=s.QQ.frac_field(y);U=DomainMatrix.from_Matrix(direct['kernel']).convert_to(F).to_sparse();V=DomainMatrix.from_Matrix(K).convert_to(F).to_sparse()
assert U.matmul(V.extract(direct['free_rows'],range(9)))==V
assert K[parent['free_rows'],:]==s.eye(9)
for row in V.to_list():
 for c in row:assert len(c.denom)==1
record=certify_pfaffian_nilpotence({'kernel':K,'parameters':[y],'inverted_parameters':[y]},'three_mixed_one_active',max_seconds=180)
assert record['residual_image_rank']==2 and record['nilpotence_power']==4
report={'status':'PASS','scope':'Fermat graph A=B=C=1,D=F=0,E=y,all y;by signed S3/all torus normalizations,all ABC nonzero and at most one DEF nonzero.',
 'conclusion':'No scalar +/-i,c0 AS-regular targets. Zero y is the previously excluded ABC-only block.',
 'all_nonzero_values_nilpotence':record,
 'argument':'In QQ[y,y^-1][v],all8Pf define I and P=SSPf. Unit-only coefficient row reduction gives P*v_i-R_i in I;residual image is auxiliary-field 2-dimensional and P(a*s+b*t)=0. Thus P(R)=0 as original Laurent identity and P^4=P(P*v)=0 mod I,globally including auxiliary rank/pole loci.',
 'uniform_kernel_dimension':9,'uniform_constraint_rank':57,
 'parent_uniform_certificate':str(path.relative_to(ROOT)),'parent_uniform_certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Two/three-active DEF charts within the three-mixed locus,two-mixed main chart,other one-point projections and the global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=int)+'\n')
print('PASS entire three-mixed one-active graph curve:uniform full kernel9,global P^4 nilpotence via original Laurent identities',flush=True)
