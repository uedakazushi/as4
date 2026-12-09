import sys
sys.path.insert(0,'code')
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from localized_linear_general import LocalLinear
from verify_cy_rankthree_biform import quadrics
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES

def run(chart):
 eta=sp.Symbol('eta');y=sp.symbols('y:6');vv=list(y);delta2=y[1]*y[3]-y[2]**2
 H=sp.Matrix([[y[i+j+1] for j in range(3)] for i in range(3)]);detH=sp.factor(H.det())
 if chart==0:params=y;allowed=[y[1],delta2,detH]
 elif chart==1:
  vv[3]=y[2]**2/y[1];params=[y[0],y[1],y[2],y[4],y[5]];allowed=[y[1],y[1]**2*y[4]-y[2]**3]
 elif chart==2:
  vv[1]=0;params=[y[0],y[2],y[3],y[4],y[5]];allowed=[y[2],sp.expand(detH.subs(y[1],0))]
 else:
  vv[1]=vv[2]=0;params=[y[0],y[3],y[4],y[5]];allowed=[y[3]]
 params=[eta,*params];allowed=[eta-2,eta+2,*allowed]
 K=sp.QQ.frac_field(*params);linear=LocalLinear(K,allowed)
 f=[sp.Rational(1,2)*(vv[i]-vv[i+1]-(eta if i==0 else 0)) for i in range(5)];h=[1,0,0,0,0];g=[sp.Rational(1,2)*(-vv[i]-vv[i+1]-(eta if i==0 else 0)) for i in range(5)]
 M=[sp.Matrix([[f[i],h[i]],[h[i],g[i]]]) for i in range(5)]
 R=sp.Matrix.hstack(WEDGES[0],WEDGES[5],WEDGES[2]-WEDGES[3],*[tensor_quad(q) for q in quadrics(M)])
 E,_,_=linear.quotient(DomainMatrix.from_Matrix(R.T).convert_to(K));ee=E.to_dod()
 relations=[[(i//4,i%4,ee.get(i,{}).get(j,K.zero)) for i in range(16) if ee.get(i,{}).get(j,K.zero)] for j in range(E.shape[1])]
 dims=[1,4];bases={0:[{():K.one}],1:[{(i,):K.one} for i in range(4)]};hist={1:{i:{i:K.one} for i in range(4)}}
 for n in range(2,6):
  dd={}
  for p in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,v in hist[n-1].get(4*p+i,{}).items():row[4*k+j]=row.get(4*k+j,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:dd[len(relations)*p+ell]=row
  mat=DomainMatrix(dd,(len(relations)*dims[n-2],4*dims[n-1]),K);C,basis,rep=linear.quotient(mat)
  dims.append(C.shape[1]);hist[n]=C.to_dod();bases[n]=[]
  for i in range(basis.shape[0]):
   out={}
   for j,v in basis.to_dod().get(i,{}).items():
    for word,c in bases[n-1][j//4].items():out[word+(j%4,)]=out.get(word+(j%4,),K.zero)+v*c
   bases[n].append({word:c for word,c in out.items() if c})
  print('chart',chart,'degree',n,'dim',dims[-1],flush=True)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for k,v in hist[n].get(4*j+i,{}).items():new[k]=new.get(k,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 for n in range(1,4):
  pair=sp.Matrix([[K.to_sympy(sum((a*b*evaluate(x+y).get(0,K.zero) for x,a in xx.items() for y,b in yy.items()),K.zero)) for yy in bases[4-n]] for xx in bases[n]])
  det=sp.factor(pair.det());print('chart',chart,'pair',n,det,flush=True);assert linear.isunit(K.from_sympy(det))

if __name__=='__main__':
 if len(sys.argv)!=2:raise SystemExit('Usage: python '+__file__+' CHART_INDEX_0_TO_3')
 run(int(sys.argv[1]))
