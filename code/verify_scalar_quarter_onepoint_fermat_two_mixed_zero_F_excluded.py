"""Whole two-mixed zero-F curve, with all exceptional parameter values covered."""
import hashlib,json
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y,reconstruct
from scalar_quarter_fixed_projection_cas import necessary_chart
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_pfaffian_unit_residue import certify_pfaffian_nilpotence
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_two_mixed_zero_F_excluded'
a,b,c,d=Y;x,y=s.symbols('x y',real=True)
path=ROOT/'certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json'
parent=next(r for r in json.loads(path.read_text())['families'] if r['name']=='two_mixed_open')
K=s.Matrix([[s.sympify(co,locals={'x':x,'y':y}).subs(y,0) for co in row] for row in parent['kernel']])
quadrics=[a*b+c*d,a*c+b*d+x*c*d,a*d+b*d,b*b,c*c,d*d]
direct=reconstruct_unit_kernel(quadrics,[x],[x]);assert direct['uniform_constraint_rank']==57 and direct['kernel'].cols==9
F=s.QQ.frac_field(x);U=DomainMatrix.from_Matrix(direct['kernel']).convert_to(F).to_sparse();V=DomainMatrix.from_Matrix(K).convert_to(F).to_sparse()
assert U.matmul(V.extract(direct['free_rows'],range(9)))==V
assert K[parent['free_rows'],:]==s.eye(9)
record=certify_pfaffian_nilpotence({'kernel':K,'parameters':[x],'inverted_parameters':[x]},'two_mixed_zero_F',max_seconds=240,allow_univariate_bezout=True)
assert record['nilpotence_power']==4 and record['residual_image_rank']==1
origin=reconstruct([q.subs(x,0) for q in quadrics],bordered=False)
zero=necessary_chart(origin,{},[],'origin',SLUG,'TWO_MIXED_ZERO_F_ORIGIN_UNIT_PASS',unit=True,timeout=60)
report={'status':'PASS','scope':'Entire two-mixed chart U=[ab+cd,ac+bd+xcd,ad+bd,bb,cc,dd],all x,including zero.',
 'conclusion':'No scalar +/-i,c0 AS-regular targets. Signed bc permutation exchanges E/F and sends D to -D,so all E*F=0 in the two-mixed locus are excluded together with the prior E=F=0 boundary.',
 'all_nonzero_parameter_values':record,'zero_parameter_strict_QQ_unit':zero,
 'parent_uniform_certificate':str(path.relative_to(ROOT)),'parent_uniform_certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
 'uniform_constraint_rank':57,'uniform_kernel_dimension':9,
 'argument':'All source and target coefficients are in QQ[x,x^-1]. Unit Gaussian steps and one polynomial Bezout row give P*v-R in the8Pf ideal;P(R)=0 is an exact original-Laurent identity,so P^4=0. Zero x is a fresh full fixed-projection QQ unit computation.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['The two-mixed chart with E*F nonzero,three-mixed remaining strata,other one-point projections and global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=int)+'\n')
print('PASS entire two-mixed zero-F curve:nonzero P^4 nilpotence with exact Bezout unit pivot,and zero fullQQunit',flush=True)
