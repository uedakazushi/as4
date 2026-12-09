"""All values of the remaining two-mixed boundary curve are excluded."""
import hashlib,json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_parametric_schur_cas import prepare_schur,global_unit_chart
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_two_mixed_boundary_excluded'
a,b,c,d=Y;x=s.Symbol('x',real=True)
data=reconstruct_unit_kernel([a*b+c*d,a*c+b*d+x*c*d,a*d,b*b,c*c,d*d],[x],[x])
assert data['uniform_constraint_rank']==57 and data['kernel'].cols==9
record=global_unit_chart(prepare_schur(data),'whole_boundary',SLUG,'TWO_MIXED_BOUNDARY_GLOBAL_UNIT_PASS',timeout=180)
refs={}
for slug in ['scalar_quarter_onepoint_fermat_graph_blocks_excluded','scalar_quarter_onepoint_fermat_remaining_atlas']:
 path=ROOT/'certificates'/(slug+'_certificate.json');assert json.loads(path.read_text())['status']=='PASS';refs[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
report={'status':'PASS','scope':'Entire two-mixed boundary U=[ab+cd,ac+bd+xcd,ad,bb,cc,dd],all x.',
 'conclusion':'No scalar +/-i,c0 AS-regular targets; x=0 is the already excluded ABC-only block.',
 'uniform_full_kernel_dimension':9,'uniform_constraint_rank':57,'kernel_domain':'x!=0,unit pivots use only constants and x powers',
 'all_nonzero_parameter_values_strict_QQ_unit':record,
 'argument':'15 raw bordered8Pfaffians+h*x*SSnum-1 form the unit ideal in QQ[v0..v8,x,h];only x-power denominators cleared,no parameter-leading division.',
 'certificate_dependencies':refs,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Two-mixed main chart,three-mixed chart,other one-point projections and global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS entire two-mixed boundary,all x:uniform full kernel9 and global QQ15Schurunit',flush=True)
