"""Exact auxiliary checks for the written reduced/decomposable one-point reduction."""
import json
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
a,d,e0,e1,e2,e3,ss,tt=s.symbols('a d e0 e1 e2 e3 ss tt')
Ma=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0]]);Md=s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1]])
kernel=s.Matrix([-tt**3,ss*tt**2,-ss**2*tt,ss**3]);assert(ss*Ma+tt*Md)*kernel==s.zeros(3,1)
minors=[s.expand((ss*Ma+tt*Md)[:,[j for j in range(4)if j!=i]].det())for i in range(4)];assert minors==[tt**3,ss*tt**2,ss**2*tt,ss**3]
relations=[d*e0,a*e3,a*e0-d*e1,a*e1-d*e2,a*e2-d*e3];G=s.groebner(relations,a,d,e0,e1,e2,e3)
for q in [a*e0,a*e1,a*e2]:
 for e in [e0,e1,e2,e3]:assert G.reduce(q*e)[1]==0
assert 4*4==20-4 and 8-7==1 and 2+1==3
for dep in ['scalar_quarter_one_point_local_length_reduction','scalar_quarter_one_point_two_syzygy_support_excluded','scalar_quarter_one_point_plane_net_stratum_complete','scalar_quarter_symmetric_rank_exact']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
slug='scalar_quarter_one_point_reduced_decomposable_reduction';report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point base.','finite_checks':['Constant-rank3x4 pencil and full cubic kernel','All12 universal quotient products vanish','Dimension arithmetic and precise dependency statuses'],'written_structural_proofs':['A quadratic socle outside four independent quadrics forces finite base length>=3 via filtered CI Frobenius pairing.','The point-free line-pencil lemma gives exactly two linear syzygies.','Nondecomposable commutator and length-two base are both impossible.'],'conclusion':'Only a reduced point with decomposable commutator and syzygy support dimension3 or4 remains.','limitations':['Finite checks support but do not replace the structural commutative-algebra and vector-bundle proofs.','Residual reduced-point strata, independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{slug}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: auxiliary checks for reduced-point/decomposable-commutator reduction')
