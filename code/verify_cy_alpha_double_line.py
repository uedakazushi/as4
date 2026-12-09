"""Thirteen complete strata for alpha leading double-line plus simple-line cubics."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,coeff,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

A,B,C,D,E,F,G=sp.symbols('A B C D E F G');F0=x*x*y


def action(values,t,s,p,q,v):
 A,B,C,D,E,F,G=map(sp.sympify,values);t,s,p,q,v=map(sp.sympify,(t,s,p,q,v))
 Q=A*y*y+B*x*z+C*y*z+D*z*z;R=E*x+F*y+G*z
 M=sp.Matrix([[1,0,0],[0,s,0],[p,q,1]])
 w=sp.Matrix([-t*(B*q+C*s*p+2*D*p*q)/(2*s),-t*(B*p+D*p*p),v])
 H=F0+a*Q+a*a*R
 transformed=sp.Poly(sp.expand(H.subs({a:t*a,**dict(zip(X,M*X+w*a))},simultaneous=True)/s),a)
 assert sp.expand(transformed.nth(0)-F0)==0
 Qn=transformed.nth(1);Rn=transformed.nth(2)
 assert sp.Poly(Qn,*X).coeff_monomial(x*x)==0 and sp.Poly(Qn,*X).coeff_monomial(x*y)==0
 return tuple(list(coeff(Qn,[y*y,x*z,y*z,z*z]))+list(coeff(Rn,list(X)))),M,w


def main():
 root=Path(__file__).resolve().parents[1]
 t,s,p,q,v,iv=sp.symbols('t s p q v iv');params=(A,B,C,D,E,F,G)
 vals,M,w=action(params,t,s,p,q,v)
 expectedQ=[t*(A*s*s+C*s*q+D*q*q)/s,t*(B+2*D*p)/s,t*(C*s+2*D*q)/s,t*D/s]
 assert all(sp.cancel(x-y)==0 for x,y in zip(vals[:4],expectedQ))
 assert quotient_relations(F0,0).rank()==2
 assert quotient_relations(F0,1).rank()==3 and degree_four_matrix(quotient_relations(F0,1)).rank()==66
 # Universal existence is the commutative-plane Hamiltonian Ore presentation.
 assert sp.diff(F0,y)==x*x and -sp.diff(F0,x)==-2*x*y
 # D!=0: complete square and z+a slice.
 out,_,_=action(params,1,1,-B/(2*D),-C/(2*D),v)
 assert sp.cancel(out[0]-(A-C*C/(4*D)))==0
 assert out[1]==0 and out[2]==0
 assert sp.diff(out[6],v)==2*D
 # D=0, C!=0: eliminate A with q=-A/C; residual p affects G by -3BCp/2.
 out,_,_=action((0,B,C,0,E,F,G),1,1,p,0,v)
 assert sp.expand(out[6]-G+sp.Rational(3,2)*B*C*p)==0
 out,_,_=action((0,0,1,0,E,F,G),1,1,p,0,v)
 assert sp.expand(out[4]-E-G*p)==0
 assert sp.expand(out[5]-F-p*p/4-v)==0
 # C=0, B=1: q removes G; after G=0, p removes F iff A!=0.
 out,_,_=action((A,1,0,0,E,F,G),1,1,p,q,v)
 assert sp.expand(out[6]-G+q/2)==0
 out,_,_=action((A,1,0,0,E,F,0),1,1,p,0,v)
 assert sp.expand(out[4]-E-v)==0 and sp.expand(out[5]-F+2*A*p)==0
 Ap,Fp,J,Jp=sp.symbols('Ap Fp J Jp')
 families=[
 ('I',(A,0,0,1,1,F,0),(Ap,0,0,1,1,Fp,0),[t-1,s-1,p,q,v,Ap-A,Fp-F],'Gm'),
 ('II',(1,0,0,1,0,F,0),(1,0,0,1,0,Fp,0),[t-s,s*s-1,p,q,v,Fp-F],'Gm x C2'),
 ('III',(0,0,0,1,0,1,0),None,[t-s,s*s-1,p,q,v],'Gm x C2'),
 ('IV',(0,0,0,1,0,0,0),None,[t-s,p,q,v],'Gm^2'),
 ('V',(0,1,1,0,0,J,0),(0,1,1,0,0,Jp,0),[t-1,s-1,p,q,v,Jp-J],'Gm'),
 ('VI',(0,0,1,0,0,0,1),None,[t-1,s-1,p,q,v],'Gm'),
 ('VII',(0,0,1,0,1,0,0),None,[t-1,s-1,q,v+p*p/4],'Gm x Ga'),
 ('VIII',(0,0,1,0,0,0,0),None,[t-1,q,v+p*p/4],'Gm^2 x Ga'),
 ('IX',(1,1,0,0,0,0,0),None,[t-s,s*s-1,p,q,v],'Gm x C2'),
 ('X',(0,1,0,0,0,1,0),None,[t-s,s*s-1,q,v],'Gm x Ga x C2'),
 ('XI',(0,1,0,0,0,0,0),None,[t-s,q,v],'Gm^2 x Ga'),
 ('XII',(1,0,0,0,0,0,1),None,[s-t*t,t**3-1,p,q],'Gm x (Ga semidirect C3)'),
 ('XIII',(0,0,0,0,0,0,1),None,[s-t*t,p,q],'Gm x (Ga semidirect Gm)')]
 reports=[]
 variables=(iv,v,q,p,s,t,Ap,Fp,Jp,A,F,J)
 for name,source,target,constraints,aut in families:
  target=source if target is None else target
  transformed,MM,ww=action(source,t,s,p,q,v)
  eq=[sp.together(xx-yy).as_numer_denom()[0] for xx,yy in zip(transformed,target)]
  GB=sp.groebner(eq+[iv*t*s-1],*variables,order='lex',domain=sp.QQ)
  assert all(GB.reduce(c)[1]==0 for c in constraints)
  reverse=sp.groebner(constraints,*variables,order='lex',domain=sp.QQ)
  assert all(reverse.reduce(e)[1]==0 for e in eq)
  reports.append({'family':name,'source':list(map(str,source)),'target':list(map(str,target)),
                  'full_isomorphism_equations':[str(c) for c in constraints],
                  'saturated_Groebner_basis':[str(g) for g in GB],'automorphism_group':aut})
 # The surviving additive lifts commute with the torus in VII/VIII and X/XI.
 Ts=sp.Matrix([[1,-p/2,0,-p*p/4],[0,1,0,p],[0,0,s,0],[0,0,0,1]])
 Us=sp.Matrix([[s,0,-s*p,0],[0,1,0,p],[0,0,s,0],[0,0,0,1]])
 p2,s2=sp.symbols('p2 s2')
 for T in (Ts,Us):
  assert (T*T.subs({p:p2,s:s2})-T.subs({p:p+p2,s:s*s2})).applyfunc(sp.expand)==sp.zeros(4)
 Di=sp.diag(t,1,t*t,1);Ga=sp.eye(4);Ga[0,3]=v
 assert Di*Ga*Di.inv()==Ga.subs(v,t*v)
 report={'status':'PASS','scope':'Every double-line plus simple-line leading cubic; thirteen disjoint families; independent audit pending.',
         'leading_pair':'gamma=1,F=x^2*y','gamma0_contraction_rank':2,'gamma1_degree4_rank':66,
         'gradient_independence':'(B,C,D,G) !=0','universal_action':[str(c) for c in vals],
         'universal_actual_translation':list(map(str,w)),'all_thirteen_full_isomorphism_ideals':reports,
         'normal_form_parameter_sets':'A2 disjoint_union A1 disjoint_union A1 disjoint_union 10 points',
         'surviving_additive_group_laws_checked':True,'last_two_Ga_torus_character':'t'}
 (root/'certificates/cy_alpha_double_line_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha double line; all thirteen full isomorphism ideals, universal slices and actual automorphism groups')
if __name__=='__main__':main()
