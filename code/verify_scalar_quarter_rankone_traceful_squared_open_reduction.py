"""Full all-value candidate cover by one normalized open chart, not an exclusion."""
import argparse
import json,runpy,hashlib
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_schur_cas import prepare_schur,global_unit_chart
from scalar_quarter_fixed_projection_kernel import PAIRS
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_traceful_squared_open_reduction'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--schur-only', action='store_true', help='Replay the original fifteen bordered Pfaffians on the all-zero chart.')
args = parser.parse_args()
parent=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_rankone_traceful_squared_reduction.py'));N=parent['N'];t=parent['t'];pre=prepare_schur({'parameters':(t,),'inverted_parameters':(t,),'kernel':N});pre['SS']*=pre['polynomial_ring'].from_expr(t+1)
flags=[('all_epsilon_zero',{5:0,8:0,1:0,4:0,10:0}),('epsilon_second',{5:0,8:0,1:0,4:1}),('epsilon_third',{5:0,8:0,1:0,4:0,10:1})];records=[]
for name, sub in flags:
    equations = []
    if name == 'all_epsilon_zero' and not args.schur_only:
        # Each 8-Pfaffian vanishes on every rank-six matrix. Keep the original
        # Schur equations and localization, and specialize the full matrix here.
        native = parent['native']
        assert native['unit_denominator_exponents'] == [0]
        values = list(native['context'].gens())
        for j, value in sub.items():
            values[j] = native['context'].constant(value)
        equations = [str(pf.compose(*values)) for _, pf in native['sources']]
        assert len(equations) == 495
        name = 'all_epsilon_zero_full'
    record = global_unit_chart(pre, name, SLUG, 'TRACEFUL_SQUARED_BOUNDARY_QQ_UNIT_PASS',
                               coordinate_substitutions=sub, timeout=90, additional_equations=equations)
    if equations:
        record['full_8_pfaffians_specialized'] = len(equations)
    records.append(record)
    print('TRACEFUL_SQUARED_BOUNDARY_PASS', name, flush=True)
v=s.symbols('v:12');values=list(v);values[1]=1;values[5]=values[8]=0;C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix(values),PAIRS):C[j,k]=s.expand(co);C[k,j]=-s.expand(co)
assert C[0,2]==1
path=ROOT/'certificates/scalar_quarter_rankone_traceful_squared_reduction_certificate.json';assert json.loads(path.read_text())['status']=='PASS'
report={'status':'PASS','scope':'Full rank6candidate coverforU=<ab,ad,b²-a²,bc,bd-ac,c²+t d²+a²>,all t!=0,-1,scalar+/-i,c0.','conclusion':'Everycandidatehasv5=v8=0andv1!=0;potentialscalarnormalizationgivesv1=1. Thisisonecompleteprojectiveopenchart,noASexistence/exclusionclaimedonit.',
 'boundary_cover':'v1=0:ifv4!=0 normalizev4=1;ifv4=0/v10!=0normalizev10=1;otherwiseallv1,v4,v10zero. AllthreewholeparameterchartsarestrictQQunits.',
 'strict_QQ_boundary_units':records,'parameter_units':'t*(t+1),theextra(t+1)multipliedONLYintothesaturationfactor,notPfaffians.',
 'open_chart':'v1=1,v5=v8=0;variablesv0,v2,v3,v4,v6,v7,v9,v10,v11andt;P_SS!=0,t*(t+1)!=0. Known2Pf C02=1.',
 'parent_certificate':str(path.relative_to(ROOT)),'parent_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Theoneopenchartitselfandregularity/fullisoareUNRESOLVED;generalrankoneAS/otherpencils/globalclassificationremainopen.']}
if not args.schur_only:
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS FULL_TRACEFUL_SQUARED_CURVE_CANDIDATES_IN_ONE_OPEN_CHART',flush=True)
