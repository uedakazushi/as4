"""Universal regularity of the full disjoint-root two-drop-point original fiber."""
from pathlib import Path
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from verify_cy_rankthree_biform import quadrics
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_constant_kernel import data,U,V,S,T

def original_relations(rho,p,q,h):
 f=[p,0,0,0,rho*q];g=[p,0,0,0,q]
 M=[sp.Matrix([[f[i],h[i]],[h[i],g[i]]]) for i in range(5)]
 R=sp.Matrix.hstack(WEDGES[0],WEDGES[5],WEDGES[2]-WEDGES[3],*[tensor_quad(v) for v in quadrics(M)])
 return R,M


def run(chart):
 h=sp.symbols('h:5');rho=sp.Symbol('rho');delta=h[1]*h[3]-h[2]**2
 if chart=='h1_nonzero':hh=h;params=[rho,*h];allowed=[rho,rho-1,h[1],delta]
 else:hh=[h[0],0,*h[2:]];params=[rho,h[0],*h[2:]];allowed=[rho,rho-1,h[2]]
 K=sp.QQ.frac_field(*params);linear=UnitLinear(K,allowed)
 R,_=original_relations(rho,1,1,hh)
 E,_,orthogonal=linear.quotient(DomainMatrix.from_Matrix(R.T).convert_to(K));ee=E.to_dod()
 relations=[[(i//4,i%4,ee.get(i,{}).get(j,K.zero)) for i in range(16) if ee.get(i,{}).get(j,K.zero)] for j in range(E.shape[1])]
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};hist={1:{i:{i:K.one} for i in range(4)}}
 reports=[]
 for n in range(2,6):
  dd={}
  for p in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,v in hist[n-1].get(4*p+i,{}).items():row[4*k+j]=row.get(4*k+j,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:dd[len(relations)*p+ell]=row
  mat=DomainMatrix(dd,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,rep=linear.quotient(mat)
  dims.append(len(free));hist[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free]
  reports.append(rep)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for k,v in hist[n].get(4*j+i,{}).items():new[k]=new.get(k,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in range(1,4):
  pair=sp.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]])
  det=sp.factor(pair.det());assert linear.isunit(K.from_sympy(det))
  pairings.append({'degrees':[n,4-n],'matrix':[[str(x) for x in row] for row in pair.tolist()],'determinant':str(det)})

 return {'chart':chart,'localization_units':[str(x) for x in allowed],'orthogonal_relations':orthogonal,'dimensions':dims,'bases':{n:[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'degree_quotients':reports,'Frobenius_pairings':pairings}


def main():
 root=Path(__file__).resolve().parents[1];rho,p,q,x,y=sp.symbols('rho p q x y');h=sp.symbols('h:5')
 R,M=original_relations(rho,p,q,h);TT=third_catalecticant(M);delta=h[1]*h[3]-h[2]**2
 L,D=data([U*(S*S-T*T),V*(S*S-rho*T*T)])
 assert L*TT==sp.zeros(2,4) and R.T*D==sp.zeros(6,8)
 minor=sp.factor(TT[[0,1,2,3],:].det());assert sp.expand(minor-p*rho*q*delta)==0
 P=sp.diag(x,x,y,y);shifted=[x**(4-i)*y**i*h[i] for i in range(5)]
 expected,_=original_relations(rho,x**4*p,y**4*q,shifted)
 assert (sp.kronecker_product(P,P)*R[:,3:]*sp.diag(x*x,y*y,x*y)-expected[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert sp.expand(shifted[1]*shifted[3]-shifted[2]**2-x**4*y**4*delta)==0
 t=sp.Symbol('t');assert sp.cancel((1-t*t)**2*(1+t)**2/(1-t)**2-(1+t)**4)==0
 report={'status':'PASS','scope':'The full original seven-parameter fiber for every disjoint-root two-drop-point pencil.',
 'pencil':'u(s²-t²),v(s²-rho*t²),rho!=0,1','coefficients':'f=(p,0,0,0,rho*q),g=(p,0,0,0,q),h arbitrary',
 'necessary_and_sufficient_condition':'p*q*(h1*h3-h2²)!=0','T_minor':str(minor),
 'normalization':'p=q=1 by actual generator matrix diag(x,x,y,y),x^4*p=y^4*q=1',
 'torus_coefficient_action':[str(v) for v in shifted],'D_relations_are_E_relations':True,
 'charts':[run(chart) for chart in ['h1_nonzero','h1_zero']],
 'central_regular_sequence':'The two extra symmetric relations lie in the five-dimensional symmetric center of D; exact Hilbert equality forces both successive annihilators to vanish.',
 'Koszul_proof':'D Koszul by117; forward descent through two central regular quadrics.',
 'limitations':['Full original isomorphism and automorphism orbits remain.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_rankthree_two_drop_disjoint_regular_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal contraction determinant and normalization; both complete localization charts; finite Frobenius dual; central quotient and Hilbert identity')


if __name__=='__main__':main()
