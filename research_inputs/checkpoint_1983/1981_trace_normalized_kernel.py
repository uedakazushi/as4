import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT,LEFT,REVLEFT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K
from sympy.polys.matrices import DomainMatrix
rec=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);r=s.Symbol('r',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in rec['kernel']]);e=[0,1,0,1,1,0,0,1,1,1,1,2];const=[s.Integer(1)]*12;const[5]=s.Rational(1,2);free=rec['free_rows'];M=s.zeros(66,12)
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  co=N[row,col]
  if co==0:continue
  aa,bb=PAIRS[free[col]];power=e[i]+e[j]-e[aa]-e[bb];assert power%2==0;M[row,col]=s.cancel(co.subs(t,(2-r)/r)*const[i]*const[j]/(const[aa]*const[bb])*(r/2)**(power//2))
assert M[free,:]==s.eye(12);degrees=set();dens=set()
for co in M:
 num,den=s.fraction(co);assert s.Poly(den,r).is_monomial;degrees.add(s.degree(num,r));dens.add(s.degree(den,r))
print('TRACE_NORMALIZED_KERNEL',M.cols,'nonzeros',sum(co!=0 for co in M),'numdegrees',degrees,'dendegrees',dens,flush=True)
a,b,c,d=Y;Q=[a*b,a*d,b*b-a*a,b*c,b*d-a*c,r*c*c+(2-r)*d*d+2*a*a];frame=s.Matrix.hstack(*[tensor_quad(q) for q in Q],*[s.I*q for q in K]);tensors=s.Matrix.hstack(*[s.kronecker_product(frame[:,i],frame[:,j])-s.kronecker_product(frame[:,j],frame[:,i]) for i,j in PAIRS]);F=s.QQ_I.frac_field(r)
for constraint in [tensors[RIGHT,:]+s.I*tensors,tensors+s.I*tensors[LEFT,:]]:
 assert DomainMatrix.from_Matrix(constraint).convert_to(F).matmul(DomainMatrix.from_Matrix(M).convert_to(F)).is_zero_matrix
print('INDEPENDENT_ALL256_BOTH_CYCLES_PASS',flush=True)
Path('work/1981_trace_normalized_kernel.json').write_text(json.dumps({'parameter':'r!=0,2','quadrics':list(map(str,Q)),'kernel':[[str(co) for co in row] for row in M.tolist()],'free_rows':free,'map':'t=(2-r)/r,mu²=r/2,frame diagonalweights explicitlyinreproducer','scope':'Fulluniformkernelviaall-valueinvertibleGL4transportandunitcolumnscales;bothcyclesindependentlyverified;notrank6/ASclassification'},indent=2)+'\n')
