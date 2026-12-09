"""One exact one-zero low-boundary AS4 example, using a Koszul filtration.

The thirteen colon identities are checked over QQ(i)[T]/(T^2-6).
This verifier does not assert regularity of every point of the corner curves.
"""
import json
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1]
rec=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_special_candidate.json').read_text())
D=build_model(True,'simple3_lambda3');v=D['symbols'];loc=dict(zip(map(str,v),v));values={loc[q]:s.sympify(text,locals=loc)for q,text in rec['values'].items()};assert set(values)==set(v)
C=D['matrix'].subs(values,simultaneous=True).applyfunc(s.expand);K=s.QQ_I;CC=DM.from_Matrix(C).convert_to(K);assert CC.rank()==6
P=s.expand(D['pfaffian'].as_expr().subs(values,simultaneous=True));assert P==s.Rational(625,32)
W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);w=list(W)
for word in product(range(4),repeat=4):
 index=lambda q:sum(c*4**(3-j)for j,c in enumerate(q));assert s.expand(w[index(word)]+s.I*w[index(word[1:]+word[:1])])==0
DW=DM.from_Matrix(W).convert_to(K);assert DW.rank()==6;flat=[]
for degree in range(1,5):
 cols=4**(4-degree);flat.append(DM.from_Matrix(s.Matrix(4**degree,cols,w)).convert_to(K).rank())
assert flat==[4,6,4,1]
N=DW.transpose().nullspace().to_list();assert len(N)==10;relations=[[(j//4,j%4,c)for j,c in enumerate(row)if c]for row in N];dims,stages=hilbert(relations,K,5);assert dims==[1,4,6,4,1,0]
t,n=s.symbols('T n');lp={'T':t};points=[s.Matrix([s.sympify(c,locals=lp)for c in row])for row in rec['points']];spaces={int(j):s.Matrix([[s.sympify(c,locals=lp)for c in row]for row in rows])if rows else s.zeros(0,4)for j,rows in rec['subspaces'].items()};table={int(j):tuple(row)for j,row in rec['filtration'].items()}
fil=certify_quadratic_cover_filtration(w,n,t,s.Integer(6),spaces,points,table,rec['full'],s.Integer(1),sample_n=0,sample_t=s.Integer(rec['sample_T']),sample_prime=rec['sample_prime'],sample_i=rec['sample_i'])
report={'status':'PASS','scope':'Oneexplicitonezerolow-boundarylambda3candidateisKoszulASregular4,H=(1-t)^(-4),NakiI;notwholecornerfamilyorclassification.','values':rec['values'],'PfSS':str(P),'full_primitive_kernel_and_256_twisted_cyclic_equations':True,'apolar_flattening_ranks':flat,'quadratic_dual_dimensions':dims,'quadratic_dual_stages':stages,'exact_filtration':fil,'proof_transfer':'FiniteapolarFrobeniusdualidentifiedbyallranksanddimensions;thirteencolonidentitiesoverQQ(i,sqrt6)proveKoszulity;dualitygivesAS4.','limitations':['Wholecornercurveregularity,specialparameters,onezero/allzerocoverage,andglobalclassificationremainopen.','Independent audit pending;novelty unsearched;finite-threecompleted30/31.']}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_special_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:explicitonezerolow-boundaryKoszulASregular4bythirteenexactcolonidentities',flush=True)
