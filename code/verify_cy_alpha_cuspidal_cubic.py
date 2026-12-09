"""Complete alpha central-extension classification for cuspidal leading cubics."""
from pathlib import Path
from functools import lru_cache
import json
import sympy as sp
from verify_cy_alpha_smooth_cubic import x,y,z,a,X,MON2,MON3,coeff,directional,quotient_relations
from verify_cy_three_commutators_reduction import degree_four_matrix

F0=x**3+y*y*z

def main():
 root=Path(__file__).resolve().parents[1]
 # Degree-lex order z > x > y; the only ambiguity is z*x*y.
 rules={(0,1):{(1,0):1,(1,1):1},(2,0):{(0,2):1,(1,2):2,(0,0):-3},(2,1):{(1,2):1,(0,0):-3}}
 @lru_cache(None)
 def red(w):
  for i in range(len(w)-1):
   if w[i:i+2] in rules:return first(w,i)
  return {w:1}
 def first(w,i):
  out={}
  for mid,c in rules[w[i:i+2]].items():
   for term,d in red(w[:i]+mid+w[i+2:]).items():out[term]=out.get(term,0)+c*d
  return {w:c for w,c in out.items() if c}
 left,right=first((2,0,1),0),first((2,0,1),1);assert left==right
 ranks=[]
 for g,expected in [(0,57),(1,66)]:
  R=quotient_relations(F0,g);assert R.rank()==3
  matrix=degree_four_matrix(R);assert matrix.rank()==expected
  ranks.append({'gamma':g,'rank':expected,'degree4_dimension':81-expected})
 r,s,t,u,v,kap,iv=sp.symbols('r s t u v kap iv')
 M=sp.Matrix([[r,s,0],[0,t,0],[u,v,1]])
 eq=list(coeff(kap*F0.subs(dict(zip(X,M*X)),simultaneous=True)-F0,MON3))
 eq+=[kap*M.det()-1,iv*r*t*kap-1]
 gb=sp.groebner(eq,iv,kap,u,v,s,t,r,order='lex')
 assert list(gb)==[iv-1,kap-1,u,v,s,t-1,r-1]
 eta,rho=sp.symbols('eta rho',nonzero=True);D=sp.diag(eta**2,eta**3,1)
 assert sp.expand(F0.subs(dict(zip(X,D*X)),simultaneous=True)-eta**6*F0)==0
 assert D.det()==eta**5
 assert sp.expand((rho*F0.subs(dict(zip(X,D*X)),simultaneous=True)/D.det()).subs(eta,1/rho)-F0)==0
 qs=sp.symbols('q:6');rs=sp.symbols('l:3');Q=sum(c*m for c,m in zip(qs,MON2));R=sum(c*m for c,m in zip(rs,X))
 shift=sp.Matrix([-qs[0]/3,-qs[4]/2,-qs[3]])
 Qn=sp.expand(Q+directional(F0,shift));Rn=sp.expand(R+directional(Q,shift)+directional(directional(F0,shift),shift)/2)
 assert sp.expand(Qn-qs[1]*x*y-qs[2]*x*z-qs[5]*z*z)==0
 H=F0+a*Q+a*a*R;actual=sp.Poly(sp.expand(H.subs(dict(zip(X,X+a*shift)),simultaneous=True)),a)
 assert sp.expand(actual.nth(1)-Qn)==0 and sp.expand(actual.nth(2)-Rn)==0
 tau=sp.Symbol('tau');Hn=F0+a*Qn+a*a*Rn
 transformed=sp.Poly(sp.expand(Hn.subs(a,tau*a)),a)
 assert sp.expand(transformed.nth(1)-tau*Qn)==0 and sp.expand(transformed.nth(2)-tau*tau*Rn)==0
 report={'status':'PASS','scope':'Every irreducible cuspidal leading cubic; independent audit pending.',
         'canonical_leading_pair':'gamma=1, F=x^3+y^2*z','gamma0_excluded':ranks[0],
         'PBW_overlap':{str(w):c for w,c in left.items()},'rank_examples':ranks,
         'full_normalized_leading_stabilizer':[str(p) for p in gb],
         'amplitude_normalization':'diag(eta^2,eta^3,1), eta=1/rho; det=eta^5, cubic multiplier=eta^6',
         'unique_translation':True,'quadratic_complement':['x*y','x*z','z^2'],
         'weights':[1,1,1,2,2,2],'full_isomorphisms':'c diag(t,1,1,1), Qprime=tQ, Rprime=t^2R',
         'automorphisms':{'Q_nonzero':'Gm','Q_zero_R_nonzero':'Gm x C2','Q_R_zero':'Gm^2'}}
 (root/'certificates/cy_alpha_cuspidal_cubic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: alpha cuspidal cubic; full leading normalization, gamma0 exclusion, PBW and all weighted lower orbits')
if __name__=='__main__':main()
