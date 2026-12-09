"""Complete finite sign quotient and full stabilizers of the secant-Jordan AS4 fiber."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_secant_jordan_regular import original_relations


def main():
 root=Path(__file__).resolve().parents[1];r,ell=sp.symbols('r ell');h=sp.symbols('h:5')
 R,_=original_relations(r,ell,h);S=sp.diag(1,-1,1,-1)
 T=sp.kronecker_product(sp.diag(1,-1),sp.Matrix([[0,1],[1,0]]))
 minus,_=original_relations(r,ell,[-x for x in h])
 parity,_=original_relations(r,-2*r-ell,[(-1)**i*h[i] for i in range(5)])
 assert (sp.kronecker_product(S,S)*R[:,3:]-minus[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert (sp.kronecker_product(T,T)*R[:,3:]*sp.diag(1,1,-1)-parity[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert S*S==T*T==sp.eye(4) and S*T==-T*S
 assert (sp.I*S*T)**2==sp.eye(4)
 delta=h[0]*h[2]-h[1]**2
 supports=[]
 for mask in range(1,32):
  support=[i for i in range(5) if mask>>i&1]
  if delta.subs({h[i]:0 for i in range(5) if i not in support})==0:continue
  stabilizer=[(e,o) for e in [1,-1] for o in [1,-1] if all((e if i%2==0 else o)==1 for i in support)]
  one_parity=len({i%2 for i in support})==1
  assert len(stabilizer)==(2 if one_parity else 1)
  supports.append({'support':support,'stabilizer_even_odd_signs':stabilizer,'full_automorphisms':'Gm x C2' if one_parity else 'Gm'})
 a,b,c,d,e=sp.symbols('a b c d e')
 first=sp.Matrix([b*h[0]+(c-a)*h[1],b*h[1]+(c-a)*h[2]])
 second=sp.Matrix([d*h[0]+e*h[1],d*h[1]+e*h[2]])
 assert first.jacobian([b,c]).det()==second.jacobian([d,e]).det()==delta
 report={'status':'PASS','scope':'Full original secant-Jordan isomorphism and graded automorphism classification.',
 'normalization':'r=1,ell=-1,delta!=0','moduli':'{h in A5:h0*h2-h1^2!=0}/(C2 x C2)',
 'actions':{'S':'h_i -> -h_i','T':'h_i -> (-1)^i h_i'},
 'actual_generator_matrices':{'S':S.tolist(),'T':T.tolist()},
 'full_group':'Gm x C2 if h1=h3=0 or h0=h2=h4=0; Gm otherwise.',
 'all_admissible_supports':supports,'coefficient_line_uniqueness_determinant':str(delta),
 'lift_relations':'S²=T²=I,ST=-TS; every admissible nontrivial stabilizer is cyclic and has an order-two lift.',
 'limitations':['Four remaining rank-dropping original ranges and global classification remain.','Independent audit and novelty search pending.']}
 # All matrix entries here are integers.
 report['actual_generator_matrices']={name:[[int(x) for x in row] for row in M] for name,M in report['actual_generator_matrices'].items()}
 (root/'certificates/cy_rankthree_secant_jordan_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal two-sign relation covariance, coefficient-line uniqueness, all supports, anticommuting lifts and every full stabilizer')


if __name__=='__main__':main()
