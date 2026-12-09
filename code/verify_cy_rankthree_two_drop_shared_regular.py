"""Universal regularity of the shared-root two-drop-point original fiber."""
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

class CombinationLinear(UnitLinear):
 def __init__(self,K,allowed):
  super().__init__(K,allowed);self.combination_log=[]
 def combine_rows(self,active):
  K=self.K
  for col in sorted({j for row in active for j in row}):
   entries=[(i,row[col]) for i,row in enumerate(active) if row.get(col,K.zero)]
   for ia,(i,v) in enumerate(entries):
    for j,w in entries[ia+1:]:
     for symbol in K.symbols:
      av=K.from_sympy(sp.diff(K.to_sympy(v),symbol));aw=K.from_sympy(sp.diff(K.to_sympy(w),symbol))
      value=aw*v-av*w
      if not self.isunit(value):continue
      # The combination coefficients must belong to the stated localization.
      for c in [av,aw]:
       denominator=sp.denom(sp.cancel(K.to_sympy(c)))
       assert self.isunit(K.from_sympy(denominator))
      row={key:aw*c for key,c in active[i].items()}
      for key,c in active[j].items():row[key]=row.get(key,K.zero)-av*c
      row={key:c for key,c in row.items() if c}
      self.combination_log.append({'column':col,'entries':[str(K.to_sympy(v)),str(K.to_sympy(w))],
                                   'coefficients':[str(K.to_sympy(aw)),str(K.to_sympy(-av))],'unit':str(K.to_sympy(value))})
      return row
  return None


def original_relations(alpha,beta,g):
 f=[-alpha,0,0,0,beta];h=[alpha,0,0,0,0]
 M=[sp.Matrix([[f[i],h[i]],[h[i],g[i]]]) for i in range(5)]
 R=sp.Matrix.hstack(WEDGES[0],WEDGES[5],WEDGES[2]-WEDGES[3],*[tensor_quad(v) for v in quadrics(M)])
 return R,M


def run(chart):
 h=sp.symbols('g:5');delta=h[1]*h[3]-h[2]**2
 if chart=='g1_nonzero':hh=h;params=list(h);allowed=[h[1],delta]
 else:hh=[h[0],0,*h[2:]];params=[h[0],*h[2:]];allowed=[h[2]]
 K=sp.QQ.frac_field(*params);linear=CombinationLinear(K,allowed)
 R,_=original_relations(1,1,hh)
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

 return {'chart':chart,'localization_units':[str(x) for x in allowed],'orthogonal_relations':orthogonal,'dimensions':dims,'bases':{n:[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'degree_quotients':reports,'Frobenius_pairings':pairings,'unit_producing_row_combinations':linear.combination_log}


def main():
 root=Path(__file__).resolve().parents[1];alpha,beta,x,y=sp.symbols('alpha beta x y');g=sp.symbols('g:5')
 R,M=original_relations(alpha,beta,g);TT=third_catalecticant(M);delta=g[1]*g[3]-g[2]**2
 L,D=data([U*S*(S+T),V*S*T])
 assert L*TT==sp.zeros(2,4) and R.T*D==sp.zeros(6,8)
 minor=sp.factor(TT[[0,1,4,5],:].det());assert sp.expand(minor+alpha*beta*delta)==0
 P=sp.diag(x,x,y,y);shifted=[x**(4-i)*y**i*g[i] for i in range(5)]
 expected,_=original_relations(x**4*alpha,y**4*beta,shifted)
 assert (sp.kronecker_product(P,P)*R[:,3:]*sp.diag(x*x,y*y,x*y)-expected[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert sp.expand(shifted[1]*shifted[3]-shifted[2]**2-x**4*y**4*delta)==0
 report={'status':'PASS','scope':'The complete original seven-parameter shared-root two-drop-point fiber.',
 'pencil':'u*s*(s+t),v*s*t','coefficients':'f=(-alpha,0,0,0,beta),h=(alpha,0,0,0,0),g arbitrary',
 'necessary_and_sufficient_condition':'alpha*beta*(g1*g3-g2²)!=0','T_minor':str(minor),
 'normalization':'alpha=beta=1 by actual row-diagonal generator matrices',
 'charts':[run(chart) for chart in ['g1_nonzero','g1_zero']],
 'Koszul_proof':'D is Koszul by117; the extra symmetric central quadrics are regular by exact Hilbert equality; forward Koszul descent applies.',
 'limitations':['Original full orbit classification remains.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_rankthree_two_drop_shared_regular_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal normalization and contraction; both localization charts including an explicit unit-producing row combination; all finite dual dimensions and perfect pairings')


if __name__=='__main__':main()
