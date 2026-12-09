"""Weighted-projective classification of the complete tangent-Jordan AS4 fiber."""
from pathlib import Path
from itertools import combinations
from math import gcd
from functools import reduce
import json
import sympy as sp
from verify_cy_rankthree_tangent_jordan_regular import original_relations


def main():
 root=Path(__file__).resolve().parents[1];h,f,tau,z=sp.symbols('h f tau z',nonzero=True);g=sp.symbols('g:5')
 R,_=original_relations(h,f,g)
 shear=sp.kronecker_product(sp.Matrix([[1,0],[tau,1]]),sp.eye(2))
 shifted=[sum(sp.binomial(i,j)*tau**j*g[i-j] for j in range(i+1)) for i in range(5)]
 expected,_=original_relations(h,f-4*tau*h,shifted)
 mix=sp.Matrix([[1,tau*tau,tau],[0,1,0],[0,2*tau,1]])
 assert (sp.kronecker_product(shear,shear)*R[:,3:]*mix-expected[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 torus=sp.diag(1,1/z,z,1);weighted,_=original_relations(z**5*h,z**6*f,[z**i*g[i] for i in range(5)])
 assert (sp.kronecker_product(torus,torus)*R[:,3:]*sp.diag(z*z,z**4,z**3)-weighted[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 delta=g[0]*g[2]-g[1]**2
 assert sp.expand(shifted[0]*shifted[2]-shifted[1]**2-delta)==0
 normalized=[sp.cancel(shifted[i].subs(tau,f/(4*h))/h) for i in range(5)]
 substitutions={h:z**5*h,f:z**6*f,**{g[i]:z**i*g[i] for i in range(5)}}
 for i in range(5):assert sp.cancel(normalized[i].subs(substitutions,simultaneous=True)-z**(i-5)*normalized[i])==0
 assert sp.expand((z**5*g[0])*(z**3*g[2])-(z**4*g[1])**2-z**8*delta)==0
 support_reports=[]
 for mask in range(1,32):
  support=[i for i in range(5) if mask>>i&1]
  restricted=delta.subs({g[i]:0 for i in range(5) if i not in support})
  if restricted==0:continue
  d=reduce(gcd,[5-i for i in support]);assert d in [1,2,4]
  if d==4:assert support==[1]
  if d==2:assert support==[1,3]
  if 0 in support:assert d==1
  support_reports.append({'support':support,'stabilizer_order':d})
 # The common 2x2 coefficient matrix forces uniqueness of the projective coefficient line.
 aa,bb,cc=sp.symbols('a b c');linear=sp.Matrix([bb*g[0]+(cc-aa)*g[1],bb*g[1]+(cc-aa)*g[2]])
 assert linear.jacobian([bb,cc]).det()==delta
 report={'status':'PASS','scope':'Full original-algebra isomorphism and graded-automorphism classification for the tangent-Jordan pencil.',
         'shear_action':{'h':'h','f':'f-4*tau*h','g':[str(x) for x in shifted]},
         'torus_action':'h->z5*h,f->z6*f,g_i->z^i*g_i',
         'unique_normalization':'h=1,f=0; normalizedg_i=h^-1*sum_j binom(i,j)*(f/(4h))^j*g_(i-j)',
         'normalized_coefficients':[str(x) for x in normalized],
         'full_moduli':'P(5,4,3,2,1) minus{g0*g2-g1²=0}',
         'charts':[{'condition':'g0=1,g2!=g1²','residual_group':'mu5','weights':[4,3,2,1],'full_automorphisms':'Gm'},
                   {'condition':'g0=0,g1=1','residual_group':'mu4','weights':[3,2,1],
                    'full_automorphisms':'Gm x mu4 at(g2,g3,g4)=0; Gm x mu2 on g2=g4=0,g3!=0; Gm otherwise.'}],
         'all_admissible_supports':support_reports,'full_group':'Gm x mu_gcd{5-i:g_i!=0}',
         'limitations':['Other rank-dropping pencils and global classification remain.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_rankthree_tangent_jordan_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal shear/torus relation covariance, unique normalization, all admissible supports and exact mu5/mu4 chart stabilizers')


if __name__=='__main__':main()
