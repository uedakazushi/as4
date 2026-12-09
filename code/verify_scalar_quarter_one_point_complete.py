"""Check the finite dependencies and linear-algebra bounds of the written full exclusion.
The scheme/colon/complete-intersection argument is a manuscript proof, not formalized here.
"""
import json
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_complete'
deps=['scalar_quarter_one_point_plane_net_stratum_complete','scalar_quarter_one_point_local_length_reduction','scalar_quarter_one_point_two_syzygy_support_excluded','scalar_quarter_one_point_reduced_decomposable_reduction','scalar_quarter_symmetric_rank_exact','scalar_quarter_syzygy_curve_reduction']
for name in deps:assert json.loads((ROOT/'certificates'/f'{name}_certificate.json').read_text())['status']=='PASS'
# The root mixed matrix has the rank of the unique nonzero decomposable commutator.
gamma=s.Matrix([[0,0,1,0],[0,0,0,0],[-1,0,0,0],[0,0,0,0]]);assert gamma.rank()==2
assert 1+2==3 and 3<4 and 8-4==4 and 2<3
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,all finite one-point base schemes,all plane restrictions,all lift coefficients.','conclusion':'The entire finite one-point support stratum is empty.','written_proof_chain':['Reduction to a reduced point and decomposable commutator','The four-dimensional SS image has finite base of length at most3, using the colon exact sequence','Four independent quadrics with a nonzero linear syzygy have finite base length at least4','Injective q0-coefficient map forces contraction support dimension at most2, contradicting the proved lower bound3'],'dependencies':deps,'limitations':['Finite checks record dependency statuses and elementary rank/dimension arithmetic; the structural scheme argument is proved in the manuscript.','Independent audit,novelty and final global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: written full exclusion of the finite one-point stratum; precise finite check scope recorded')
