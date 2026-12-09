"""Universal localized finite Koszul filtration for the secant-Jordan original fiber."""
from pathlib import Path
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_biform import quadrics
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_constant_kernel import models,data

class UnitLinear:
 def __init__(self,K,allowed):self.K=K;self.allowed=allowed;self.cache={}
 def combine_rows(self,active):return None
 def isunit(self,v):
  if not v:return False
  if v.numer.is_ground and v.denom.is_ground:return True
  if v in self.cache:return self.cache[v]
  n,d=sp.together(self.K.to_sympy(v)).as_numer_denom();factors=sp.factor_list(n)[1]+sp.factor_list(d)[1]
  result=all(any(sp.expand(f-a)==0 or sp.expand(f+a)==0 for a in self.allowed) for f,e in factors)
  self.cache[v]=result;return result
 def quotient(self,matrix):
  K=self.K;data=matrix.to_dod();active=[dict(row) for row in data.values() if row];piv=[];rows=[];values=[]
  while active:
   choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if v.numer.is_ground and v.denom.is_ground]
   if not choices:choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if self.isunit(v)]
   if not choices:
    combined=self.combine_rows(active)
    if combined:
     active.append(combined)
     choices=[(len(combined),len(active)-1,j) for j,v in combined.items() if self.isunit(v)]
   if not choices:
    print('STUCK',matrix.shape,len(active),'entries',[str(self.K.to_sympy(v)) for v in list(active[0].values())[:5]],flush=True);raise AssertionError('nonunit')
   _,i,col=min(choices);row=active.pop(i);value=row[col];values.append(str(K.to_sympy(value)));row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row)
   new=[]
   for other in active:
    c=other.get(col,K.zero)
    if c:
     other=dict(other)
     for j,v in row.items():
      val=other.get(j,K.zero)-c*v
      if val:other[j]=val
      else:other.pop(j,None)
    if other:new.append(other)
   active=new
  free=[i for i in range(matrix.shape[1]) if i not in piv];coord={j:{i:K.one} for i,j in enumerate(free)}
  for col,row in reversed(list(zip(piv,rows))):
   out={}
   for j,v in row.items():
    if j==col:continue
    for k,c in coord[j].items():out[k]=out.get(k,K.zero)-v*c
   coord[col]={j:v for j,v in out.items() if v}
  C=DomainMatrix({j:row for j,row in coord.items() if row},(matrix.shape[1],len(free)),K)
  assert (matrix*C).is_zero_matrix
  assert C.extract(free,list(range(len(free)))) == DomainMatrix.eye(len(free),K)
  return C,free,{'shape':matrix.shape,'rank':len(piv),'pivots':piv,'values':values,'free':free}

def original_relations(r,ell,h):
 f=[0,0,0,r,ell];g=[0,0,0,-r,-2*r-ell]
 matrices=[sp.Matrix([[f[i],h[i]],[h[i],g[i]]]) for i in range(5)]
 R=sp.Matrix.hstack(WEDGES[0],WEDGES[5],WEDGES[2]-WEDGES[3],*[tensor_quad(q) for q in quadrics(matrices)])
 return R,matrices


def run(chart):
 hh=sp.symbols('h:5');delta=hh[0]*hh[2]-hh[1]**2
 if chart=='h0_nonzero':params=hh;values=hh;allowed=[hh[0],delta]
 else:params=hh[1:];values=[0,*hh[1:]];allowed=[hh[1]]
 K=sp.QQ.frac_field(*params);linear=UnitLinear(K,allowed)
 R,_=original_relations(1,-1,values)
 mat=DomainMatrix.from_Matrix(R.T).convert_to(K);E,_,rep=linear.quotient(mat);relations=[]
 EE=E.to_dod()
 for ell in range(E.shape[1]):relations.append([(i//4,i%4,EE.get(i,{}).get(ell,K.zero)) for i in range(16) if EE.get(i,{}).get(ell,K.zero)])
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};history={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,v in mult.get(4*pre+i,{}).items():
      key=4*k+j;row[key]=row.get(key,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:data[len(relations)*pre+ell]=row
  matrix=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K)
  C,free,report=linear.quotient(matrix);history[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)

 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in range(1,4):
  pair=sp.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]])
  det=sp.factor(pair.det());assert linear.isunit(K.from_sympy(det))
  pairings.append({'degrees':[n,4-n],'matrix':[[str(x) for x in row] for row in pair.tolist()],'determinant':str(det)})
 # Nine coordinate right ideals.
 family=[0,1,2,3,5,7,10,11,15];ideals={};checks={};ideal_reports={}
 for mask in family:
  ideals[mask]=[0];checks[mask]={};ideal_reports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]]
   mat=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K)
   C,free,report=linear.quotient(mat);ideals[mask].append(report['rank']);checks[mask][n]=C;ideal_reports[mask].append(report)
  ideals[mask].append(0)

 edges={1:(0,1,0),2:(0,2,1),3:(2,5,0),5:(1,3,2),7:(3,7,2),10:(2,3,3),11:(3,11,3),15:(7,15,3)}
 for I,(J,KK,x) in edges.items():
  # Degree-one inclusion x*K_1 lies inJ_2 implies the entire right-ideal inclusion.
  C=checks[J][2]
  for y in range(4):
   if KK>>y&1:
    row=DomainMatrix({0:evaluate((x,y))},(1,dims[2]),K);assert (row*C).is_zero_matrix,(chart,I,J,KK,x,y)
  for n in range(5):assert ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1],(chart,I,n)
 return {'chart':chart,'localization_units':[str(x) for x in allowed],'orthogonal_relations':rep,'dimensions':dims,'bases':{n:[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'degree_quotients':reports,'Frobenius_pairings':pairings,'ideal_Hilbert_vectors':ideals,'ideal_component_pivots':ideal_reports,'colon_edges':{I:{'J':J,'K':KK,'x':'abcd'[x]} for I,(J,KK,x) in edges.items()},'all_colon_inclusions_and_dimensions':True}

def main():
 root=Path(__file__).resolve().parents[1];r,ell,tau=sp.symbols('r ell tau');h=sp.symbols('h:5');delta=h[0]*h[2]-h[1]**2
 R,M=original_relations(r,ell,h);TT=third_catalecticant(M);L,_=data(models()[2][1]);assert L*TT==sp.zeros(2,4)
 minor=sp.factor(TT[[0,1,2,3],:].det());assert sp.expand(minor+r*r*delta)==0
 shifted=[sum(sp.binomial(i,j)*tau**j*h[i-j] for j in range(i+1)) for i in range(5)]
 P=sp.kronecker_product(sp.Matrix([[1,0],[tau,1]]),sp.eye(2));mix=sp.Matrix([[1,tau*tau,tau],[0,1,0],[0,2*tau,1]])
 expected,_=original_relations(r,ell+4*tau*r,shifted)
 assert (sp.kronecker_product(P,P)*R[:,3:]*mix-expected[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert sp.expand(shifted[0]*shifted[2]-shifted[1]**2-delta)==0
 assert sp.cancel((ell+4*tau*r).subs(tau,-(r+ell)/(4*r))/r)==-1
 report={'status':'PASS','scope':'Full original secant-Jordan AS4 fiber; universal exact localization and a finite Koszul filtration.',
 'condition':'r!=0 and delta=h0*h2-h1^2!=0','T_minor':str(minor),'normalization':'r=1,ell=-1 via global coefficient scaling and unique shear',
 'shear_h':[str(x) for x in shifted],'charts':[run(chart) for chart in ['h0_nonzero','h0_zero']],
 'limitations':['D Koszulity is not claimed.','Global classification, independent audit and novelty search remain.']}
 (root/'certificates/cy_rankthree_secant_jordan_regular_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal seven-parameter normalization; both localization charts; Frobenius pairings; all nine right ideals and eight exact colons; full Koszul filtration')


if __name__=='__main__':main()
