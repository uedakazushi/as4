"""Complete finite16/32-action classification of disjoint-root two-drop-point AS4 fibers."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_two_drop_disjoint_regular import original_relations
r=sp.Symbol('r',nonzero=True);h=sp.symbols('h:5');rho=r**4
U=sp.kronecker_product(sp.Matrix([[0,1/r],[1,0]]),sp.Matrix([[0,r*r],[1,0]]))
GU=sp.zeros(5)
for i in range(5):GU[i,4-i]=r**(i-2)
K=sp.kronecker_product(sp.diag(1,1/r),sp.Matrix([[0,1],[1,0]]));GK=sp.diag(*[r**(-i) for i in range(5)])

def reduce_special(x):
 x=sp.expand(x.subs(sp.I,r*r))
 ans=0
 for term in sp.Add.make_args(x):
  power=term.as_powers_dict().get(r,0);assert int(power)==power
  power=int(power);ans+=sp.cancel(term/r**power)*sp.Integer(-1)**(power//4)*r**(power%4)
 return sp.expand(ans)

def group(special):
 reduce=reduce_special if special else sp.cancel
 normal=lambda M:M.applyfunc(reduce)
 generators=[('R',sp.diag(*[sp.I**i for i in range(5)]),sp.diag(1,1,sp.I,sp.I)),('S',-sp.eye(5),sp.diag(1,-1,1,-1)),('U',GU,U)]
 if special:generators.append(('K',GK,K))
 generators=[(name,normal(G),normal(P)) for name,G,P in generators]
 elems=[('',sp.eye(5),sp.eye(4))];lookup={tuple(sp.eye(5)):0};i=0
 while i<len(elems):
  word,G,P=elems[i]
  for name,A,B in generators:
   newG=normal(A*G);newP=normal(B*P);key=tuple(newG)
   if key not in lookup:lookup[key]=len(elems);elems.append((name+word,newG,newP))
   else:
    oldP=elems[lookup[key]][2];diff=normal(newP*oldP.inv());scalar=diff[0,0]
    assert scalar!=0 and diff==scalar*sp.eye(4),(special,word,name,diff)
  assert len(elems)<=32;i+=1

 assert len(elems)==(32 if special else 16)
 return elems,normal,generators

def main():
 root=Path(__file__).resolve().parents[1]
 R,_=original_relations(rho,1,1,h)
 expected,_=original_relations(rho,1,1,list(GU*sp.Matrix(h)))
 mix=sp.Matrix([[0,1,0],[1/r**2,0,0],[0,0,1/r]])
 assert (sp.kronecker_product(U,U)*R[:,3:]*mix-expected[:,3:]).applyfunc(sp.cancel)==sp.zeros(16,3)
 expected,_=original_relations(1/rho,1,1,list(GK*sp.Matrix(h)))
 assert (sp.kronecker_product(K,K)*R[:,3:]*sp.diag(1,1/r**2,1/r)-expected[:,3:]).applyfunc(sp.cancel)==sp.zeros(16,3)
 PS=sp.diag(1,-1,1,-1);PR=sp.diag(1,1,sp.I,sp.I)
 minus,_=original_relations(rho,1,1,[-x for x in h]);rotated,_=original_relations(rho,1,1,[sp.I**i*h[i] for i in range(5)])
 assert (sp.kronecker_product(PS,PS)*R[:,3:]-minus[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert (sp.kronecker_product(PR,PR)*R[:,3:]*sp.diag(1,-1,sp.I)-rotated[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert U*U==r*sp.eye(4)
 delta=h[1]*h[3]-h[2]**2
 inv=GK*sp.Matrix(h);assert sp.cancel(inv[1]*inv[3]-inv[2]**2-delta/r**4)==0
 assert sp.Matrix([[h[2],h[1]],[h[3],h[2]]]).det()==-delta
 reports=[]
 for special in [False,True]:
  elems,normal,gens=group(special);byname={name:(G,P) for name,G,P in gens}
  base='K' if special else 'R';GG,PP=byname[base];SS,SP=byname['S'];UU,UP=byname['U']
  canonical=[]
  for e in range(2):
   for j in range(8 if special else 4):
    for k in range(2):
     G=normal(SS**e*GG**j*UU**k);P=normal(SP**e*PP**j*UP**k)
     out=G*sp.Matrix(h);newdelta=normal(sp.Matrix([[out[1]*out[3]-out[2]**2]]))[0]
     ratio=sp.cancel(newdelta/delta);assert ratio in [1,-1]
     canonical.append({'exponents':[e,j,k],'coefficient_matrix':[[str(x) for x in row] for row in G.tolist()],
                       'actual_generator_lift':[[str(x) for x in row] for row in P.tolist()],'delta_multiplier':str(ratio)})
  assert {tuple(normal(sp.Matrix([[sp.sympify(x,locals={'r':r}) for x in row] for row in entry['coefficient_matrix']]))) for entry in canonical}=={tuple(G) for word,G,P in elems}
  reports.append({'rho':'-1' if special else 'rho!=0,1,-1','root_convention':'r^4=-1,epsilon=r²' if special else 'r^4=rho,epsilon²=-1',
                  'number_of_actions':len(elems),'canonical_forms':'S^e*K^j*U^k' if special else 'S^e*R^j*U^k','elements':canonical,
                  'all_generator_products_close_up_to_nonzero_scalar':True})
 report={'status':'PASS','scope':'Complete original disjoint-root two-drop-point isomorphism and full graded automorphism classification.',
         'normalization':'p=q=1,rho!=0,1,delta=h1*h3-h2²!=0',
         'parameter_identifications':'rho_prime=rho orrho^-1 only',
         'inversion':'rho->rho^-1,h_i->r^-i*h_i via actualK; root choices differ by listed finite actions',
         'full_automorphisms':'All nonzero scalar multiples of exactly those listed actual lifts whose coefficient matrix fixesh.',
         'finite_groups':reports,'generic_full_automorphisms':'Gm',
         'limitations':['The actual matrix union includes every special coefficient; no unproved abstract splitting is imposed.','Two linear-rank-drop original ranges and global classification remain.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_rankthree_two_drop_disjoint_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal16/32 coefficient actions and actual lifts; parameter inversion; exact finite normal forms and all scalar closure checks')


if __name__=='__main__':main()
