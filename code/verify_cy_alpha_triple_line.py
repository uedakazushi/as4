"""Complete alpha classification for a triple leading line."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,coeff,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

F0=x**3


def triangular_transform(Q,R,t,r,u,p,q,f,g):
 Q,R,t,r,u,p,q,f,g=map(sp.sympify,(Q,R,t,r,u,p,q,f,g))
 M=sp.Matrix([[1,0,0],[p,r,0],[q,u,1/r]])
 raw=sp.expand(Q.subs(dict(zip(X,M*X)),simultaneous=True));k=sp.Poly(raw,*X).coeff_monomial(x*x)
 w=sp.Matrix([-t*k/3,f,g])
 H=F0+a*Q+a*a*R
 result=sp.Poly(sp.expand(H.subs({a:t*a,**dict(zip(X,M*X+w*a))},simultaneous=True)),a)
 assert sp.expand(result.nth(0)-F0)==0
 assert sp.Poly(result.nth(1),*X).coeff_monomial(x*x)==0
 return result.nth(1),result.nth(2),M,w


def main():
 root=Path(__file__).resolve().parents[1]
 assert quotient_relations(F0,0).rank()==1
 assert degree_four_matrix(quotient_relations(F0,1)).rank()==66
 E=sp.Symbol('E');canonical=[('I',y*z,E*x),('II',y*y+x*z,0),('III',y*y,z),('IV',x*y,z)]
 mon4=[x*x,a*x,a*y,a*z,a*a]
 minor_columns=[(0,3,2),(0,2,1),(0,2,4),(0,1,4)]
 gradient_minors=[]
 for (name,Q,R),cols in zip(canonical,minor_columns):
  H=F0+a*Q+a*a*R
  C=sp.Matrix([[sp.Poly(sp.diff(H,v),a,x,y,z).coeff_monomial(m) for m in mon4] for v in X])
  det=C[:,cols].det();assert det in (3,-3,6,-6)
  gradient_minors.append({'family':name,'fixed_nonzero_gradient_minor':int(det)})
 t,r,u,p,q,f,g,iv=sp.symbols('t r u p q f g iv')
 cases=[('II',y*y+x*z,sp.S.Zero,[t*r*r-1,r**3-1,2*r*p+u,q+p*p,f,g]),
        ('III',y*y,z,[t*r*r-1,r**5-1,p,q,2*r**3*f+u]),
        ('IV',x*y,z,[t*r-1,r**3-1,r*p-3*u,r*f+q])]
 reports=[];variables=(iv,g,f,q,p,u,t,r)
 for name,Q,R,constraints in cases:
  Qp,Rp,M,w=triangular_transform(Q,R,t,r,u,p,q,f,g)
  eq=[sp.together(c).as_numer_denom()[0] for c in list(coeff(Qp-Q,MON2))+list(coeff(Rp-R,list(X)))]
  GB=sp.groebner(eq+[iv*r*t-1],*variables,order='lex',domain=sp.QQ)
  assert all(GB.reduce(c)[1]==0 for c in constraints)
  reverse=sp.groebner(constraints+[iv*r*t-1],*variables,order='lex',domain=sp.QQ)
  assert all(reverse.reduce(c)[1]==0 for c in eq)
  reports.append({'family':name,'full_stabilizer_equations':[str(c) for c in constraints],
                  'saturated_Groebner_basis':[str(c) for c in GB]})
 # The normalization steps that distinguish the rank1 and rank0 cases.
 G,F=sp.symbols('G F')
 Qp,Rp,_,_=triangular_transform(y*y+x*z,G*z,1,1,0,0,q,f,g)
 assert sp.expand(coeff(Rp,list(X))[2]-G+q/3)==0
 Qp,Rp,_,_=triangular_transform(y*y,G*z,t,r,u,0,q,f,g)
 assert sp.cancel(coeff(Rp,list(X))[2]-t*t*G/r)==0
 Qp,Rp,_,_=triangular_transform(x*y,F*y+G*z,1/r,r,u,p,q,f,g)
 assert sp.cancel(coeff(Rp,list(X))[1]-(F/r+G*u/r**2-p/(3*r)))==0
 # Nondegenerate quadratic case: two exhaustive normalizer branches.
 rr=sp.Symbol('rr',nonzero=True);J2=sp.Matrix([[0,1],[-1,0]])
 for tt,A2 in [(sp.S.One,sp.diag(rr,1/rr)),(-sp.S.One,sp.Matrix([[0,rr],[-1/rr,0]]))]:
  M=sp.diag(1,A2);H=F0+a*y*z+a*a*E*x
  changed=sp.expand(H.subs({a:tt*a,**dict(zip(X,M*X))},simultaneous=True)-H)
  assert changed==0 and M.det()==1
 NormalD=sp.diag(1,1,rr,1/rr);NormalJ=sp.diag(-1,1,J2.T)
 assert NormalJ**2==NormalD.subs(rr,-1)
 assert NormalJ*NormalD*NormalJ.inv()==NormalD.subs(rr,1/rr)
 # Explicit additive coordinates in all three isolated families.
 s1,s2,h1,h2,l1,l2=sp.symbols('s1 s2 h1 h2 l1 l2')
 def N2(s):return sp.Matrix([[1,0,0,0],[0,1,-s/2,-s*s/4],[0,0,1,s],[0,0,0,1]])
 def N3(s,h):return sp.Matrix([[1,0,-s/2,h-s*s/4],[0,1,0,0],[0,0,1,s],[0,0,0,1]])
 def N4(s,l,h):
  q=l+3*s*s/2;w=h-s*l-s**3/2
  return sp.Matrix([[1,-s,-q,w],[0,1,3*s,q],[0,0,1,s],[0,0,0,1]])
 assert (N2(s1)*N2(s2)-N2(s1+s2)).applyfunc(sp.expand)==sp.zeros(4)
 assert (N3(s1,h1)*N3(s2,h2)-N3(s1+s2,h1+h2)).applyfunc(sp.expand)==sp.zeros(4)
 assert (N4(s1,l1,h1)*N4(s2,l2,h2)-N4(s1+s2,l1+l2,h1+h2)).applyfunc(sp.expand)==sp.zeros(4)
 def zero_mod(matrix,n):
  return all(sp.rem(sp.cancel(c).as_numer_denom()[0],r**n-1,r)==0 for c in matrix)
 D23=sp.diag(r**-2,1,r,r**-1);D4=sp.diag(r**-1,1,r,r**-1)
 assert zero_mod(D23*N2(s1)*D23.inv()-N2(s1/r),3)
 assert zero_mod(D23*N3(s1,h1)*D23.inv()-N3(r*r*s1,r**4*h1),5)
 assert zero_mod(D4*N4(s1,l1,h1)*D4.inv()-N4(r*r*s1,r*l1,h1),3)
 # Direct relation of every unipotent lift with the canonical Hamiltonian.
 for (name,Q,R),N in zip(canonical[1:],[N2(s1),N3(s1,h1),N4(s1,l1,h1)]):
  M=N[1:,1:].T;w=N[0,1:].T;H=F0+a*Q+a*a*R
  change=sp.Poly(sp.expand(H.subs({a:N[0,0]*a,**dict(zip(X,M*X+w*a))},simultaneous=True)-H),a)
  assert all(sp.expand(change.nth(i))==0 for i in range(3))
 report={'status':'PASS','scope':'All triple leading lines; four disjoint families; independent audit pending.',
         'gamma0_contraction_rank':1,'gamma1_degree4_rank':66,'gradient_minors':gradient_minors,
         'isolated_full_stabilizer_ideals':reports,'nondegenerate_family':'Q=y*z,R=E*x; E unique',
         'nondegenerate_aut':'Gm x N_SL2(T); J^2=D(-1), J D(r) J^-1=D(r^-1)',
         'additive_group_laws':True,'finite_actions':{'II':'C3 weight -1','III':'C5 weights2,4','IV':'C3 weights2,1,0'},
         'all_actual_unipotent_lifts_checked':True,'normal_form_parameter_set':'A1 disjoint_union 3 points'}
 (root/'certificates/cy_alpha_triple_line_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha triple line; four complete families, full saturated stabilizers, nonsplit torus normalizer and finite actions')
if __name__=='__main__':main()
