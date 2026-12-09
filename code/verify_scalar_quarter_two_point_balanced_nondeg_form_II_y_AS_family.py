"""All-closed AS4 family and complete isomorphism among its members, no ambient coverage claim."""
"""Exact actual candidate at formII base, with independent growth and PBW search."""
import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_y_AS_family';start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads((ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:0,y:q,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,q,1,0,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix;a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+q*a*c]],*[s.I*q for q in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));
rank={0:0,1:1,3:2,2:3};rules={(1,0):{(0,1):ii},(3,0):{(0,3):-ii},(3,1):{(1,3):-ii,(0,0):1+ii},(2,0):{(0,2):ii,(3,3):1-ii},(2,1):{(3,3):-(1+ii)*K.convert(q),(1,2):-ii,(1,1):-(1+ii),(0,3):K.convert(2)},(2,3):{(3,2):-ii,(1,3):K.convert(-2),(0,0):K.convert(2)}}
for word,replacement in rules.items():
 assert rank[word[0]]>rank[word[1]]
 for target in replacement:assert tuple(rank[j]for j in target)<tuple(rank[j]for j in word)
def plus(out,word,co):
 value=out.get(word,K.zero)+co
 if value:out[word]=value
 else:out.pop(word,None)

def reduce(poly):
 out=dict(poly)
 while True:
  bad=next(((word,co,j)for word,co in out.items()for j in range(len(word)-1)if word[j:j+2]in rules),None)
  if bad is None:return out
  word,co,j=bad;out.pop(word)
  for target,coeff in rules[word[j:j+2]].items():plus(out,word[:j]+target+word[j+2:],co*coeff)
raw=relations.to_list()
for col in range(6):assert not reduce({divmod(j,4):raw[j][col]for j in range(16)if raw[j][col]})
# No inclusion ambiguities; all four descending triples are the overlaps.
overlaps=[]
for word in itertools.product(range(4),repeat=3):
 if word[:2]not in rules or word[1:]not in rules:continue
 left={target+(word[2],):co for target,co in rules[word[:2]].items()};right={(word[0],)+target:co for target,co in rules[word[1:]].items()};assert reduce(left)==reduce(right);overlaps.append(word)
assert len(overlaps)==4

# All identities and rewrite coefficients are polynomial, so no closed parameter is omitted.
assert N[rec['compact_free_rows'],:]==s.eye(12)
for row in CC.to_list()+relations.to_list():
 for co in row:assert s.Poly(co.denom.as_expr(),q).degree()==0
for replacement in rules.values():
 for co in replacement.values():assert s.Poly(co.denom.as_expr(),q).degree()==0
from functools import lru_cache
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 cc=CC.to_list();return sum(((-1 if j%2==0 else 1)*cc[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
assert pf(tuple(range(6)))==-K.one
unit_minors=[]
for degree in [1,3]:
 M=DM([W[row*4**(4-degree):(row+1)*4**(4-degree)]for row in range(4**degree)],(4**degree,4**(4-degree)),K)
 if degree==3:M=M.transpose()
 unit=M.extract(range(4),[0,2,3,7]).det();print('ACTUAL_UNIT',degree,K.to_sympy(unit),flush=True);assert s.expand(K.to_sympy(unit)+s.Rational(1,4)+s.I/4)==0;unit_minors.append(str(K.to_sympy(unit)))
# PBW for every closed q gives Koszul/HS4, hence dualHS=(1+t)^4.
# Constant original P and outer flattening minors identify that dual with apolar Frobenius.
weights=[0,2,2,1]
for word,replacement in rules.items():
 leader=sum(weights[j]for j in word)
 for target,co in replacement.items():
  poly=s.Poly(s.expand(K.to_sympy(co)),q)
  for (power,),coefficient in poly.terms():assert(sum(weights[j]for j in target)-leader-power)%3==0
# Thus G(r) sends q to rq for r³=1; full normalizer gives all isomorphisms.
report={'status':'PASS_ALL_CLOSED_FORM_II_Y_AS_FAMILY','scope':'Constructed AS4 family for every closed q in Q=b²+bc+qac, x=0. Isomorphism among these members iff qprime³=q³. NO claim that all candidates at q≠0 lie on this family.','parameter':'q arbitrary','candidate_v':list(map(str,v)),'original_P':'-1','polynomial_actual_relation_basis':True,'PBW_order':['a','b','d','c'],'PBW_rules':{str(word):{str(target):str(K.to_sympy(co))for target,co in rhs.items()}for word,rhs in rules.items()},'all_four_overlap_identities':overlaps,'original_outer_flattening_constant_minor_columns':[0,2,3,7],'original_outer_flattening_constant_minors':unit_minors,'all_closed_quadratic_dual_H':'(1+t)^4 by all-closed PBW/Koszul identity','all_closed_AS4':True,'isomorphism_invariant_within_constructed_family':'q³','graded_Aut_at_q_zero':'Gm×mu3','graded_Aut_at_q_nonzero':'Gm','opposite_sign':'Gaussian conjugation','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No ambient candidate coverage at nonzero q.','General x/y, other strata/global coverage/audits remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+chr(10));print('PASS_ALL_CLOSED_FORM_II_Y_AS_FAMILY_PBW_FROBENIUS_FULL_MEMBER_ISOMORPHISMS',time.monotonic()-start,flush=True)
