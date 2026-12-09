from pathlib import Path
slug='scalar_quarter_two_point_balanced_nondeg_form_II_y_AS_family';base=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_base_complete.py').read_text();prefix=Path('work/2575_form_II_y_flattening_units.py').read_text();prefix=prefix[:prefix.index('rows=[]')];prefix=prefix.replace("sys.path.insert(0,'code')","sys.path.insert(0,str(Path(__file__).resolve().parent))").replace("start=time.monotonic();q=", "ROOT=Path(__file__).resolve().parents[1];SLUG='"+slug+"';start=time.monotonic();q=").replace('data=json.loads(Path(','data=json.loads((ROOT/');prefix=prefix.replace('R=frame*TG;', 'relations=frame*TG;')
a=base.index('rank={');b=base.index('# Fresh original cyclic');pbw=base[a:b];pbw=pbw.replace('(2,1):{(1,2):-ii,','(2,1):{(3,3):-(1+ii)*K.convert(q),(1,2):-ii,');pbw=pbw[:pbw.index('# Original apolar')]
extra='''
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
 unit=M.extract(range(4),[0,2,3,7]).det();assert unit==K.convert(-s.Rational(1,4)-s.I/4);unit_minors.append(str(K.to_sympy(unit)))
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
'''
Path('code/verify_'+slug+'.py').write_text('"""All-closed AS4 family and complete isomorphism among its members, no ambient coverage claim."""\n'+prefix+pbw+extra)
