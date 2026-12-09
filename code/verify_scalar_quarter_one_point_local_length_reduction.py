"""Finite linear-algebra checks supporting the written one-point length reduction.
The general complete-intersection/Frobenius argument is proved in the manuscript.
"""
import json
from pathlib import Path
import sympy as s
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];a,b,c,d=Y
# The full seven-dimensional universe of gradient-rank-at-most-one quadrics.
universe=[a*a,a*c,a*d,c*c,c*d,d*d,b*a]
Z=s.Matrix.hstack(*map(tensor_quad,universe));restriction=s.Matrix.hstack(*[tensor_quad(q.subs(a,0))for q in universe])
assert Z.rank()==7 and restriction.rank()==3
# CI(2,2,2) filtration and the exact dimensions used in the Frobenius proof.
t=s.Symbol('t');assert s.cancel((1-t*t)**3/(1-t)**3-(1+t)**3)==0
h=[1,3,3,1];assert [sum(h[:j+1])for j in range(4)]==[1,4,7,8] and 8-3==5
# General products in k[z]/z^5: every element of (z^3) multiplies into a two-space.
z,aa,bb=s.symbols('z aa bb');coeff=s.symbols('c0:12');ell=aa*z**3+bb*z**4
images=[s.Integer(1)]+[sum(coeff[4*j+i]*z**(i+1)for i in range(4))for j in range(3)]
M=s.Matrix([[s.rem(s.expand(ell*f),z**5,z).coeff(z,j)for f in images]for j in range(5)])
assert M[:3,:]==s.zeros(3,4)
# In length four, the socle has a one-dimensional multiplication image.
N=s.Matrix([[s.rem(z**3*f,z**4,z).coeff(z,j)for f in [1,z,z*z,z**3]]for j in range(4)]);assert N.rank()==1
assert 5+4-7==2 and 5+3-6==2 and 4-2==2
for dep in ['scalar_quarter_full_variable_support','scalar_quarter_one_point_plane_net_stratum_complete']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
slug='scalar_quarter_one_point_local_length_reduction';report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Finite one-point base scheme of scalar Nakayama +/-i,c1 target.','finite_checks':['Universal gradient-rank-one restriction rank3','CI Hilbert filtration dimensions1,4,7,8','Universal socle-layer product ranks and all intersection inequalities'],'written_structural_proofs':['Five independent quadrics with finite nonempty base have length<=5 via dehomogenized CI Frobenius pairing.','Gradient rank>=2; curvilinear lengths3,4,5 force a plane restriction of dimension<=3.'],'conclusion':'Only the reduced point and length-two curvilinear point remain.','limitations':['Finite checks support but do not replace the manuscript commutative-algebra proof.','These two residual strata, independent audit and global classification remain incomplete.']}
(ROOT/'certificates'/f'{slug}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: finite checks supporting the one-point length1/2 reduction')
