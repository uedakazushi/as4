"""Unregistered exploratory generic A0 Hilbert computation; unfinished, no PASS claim."""
import sys,json,time
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from exact_localized_quotients import FastDomain
from exact_multivariate_hilbert import quotient
from verify_cy_one_commutator_double_split_full_zero_external import x,g,R
pp,mm,vv=s.symbols('pp mm vv');K=FastDomain([pp,mm,vv]);P,M,V=[K.from_sympy(a) for a in [pp,mm,vv]]
S=(P+M)/2;T=(P-M)/2;H=K(1)/64-P*P/4;KK=K(1)/64-M*M/4;L=M/(KK*P);Z=KK/S
EE=V+KK*KK/S;FF=V-KK*KK/T;DD=KK*P*Z-M*V-2*KK*KK
NN=M*H*Z*V+2*KK*KK*H*Z+KK*M*P*V-P*V*V+KK**3*P
values={x[2]:(Z*Z+V/S)/EE,x[6]:Z,x[7]:-NN/DD,x[8]:V}
values[x[4]]=(values[x[7]]**2-H*H*V/T)/FF
values[x[5]]=L*(values[x[7]]-H*Z)+V/KK
values[x[1]]=L*(values[x[5]]-H*values[x[2]]-S)+Z/KK
values[x[3]]=L*(values[x[4]]-H*values[x[5]]-H*T)+values[x[7]]/KK
values[x[0]]=L*(values[x[3]]-H*values[x[1]])+(values[x[5]]-M)/KK
values.update({x[9]:S,x[10]:K.one,x[11]:K.one,x[12]:H,x[13]:KK,x[14]:T,g:K(1)/8})
def evaluate_polynomial(expr):
 out=K.zero
 for powers,coef in s.Poly(expr,*x,g).terms():
  term=K.from_sympy(coef)
  for var,n in zip([*x,g],powers):
   if n:term=term*values[var]**int(n)
  out=out+term
 return out
start=time.monotonic();scale=[1,1,1,1]
RDM=DomainMatrix({i:{j:evaluate_polynomial(R[i,j])*scale[i//4]*scale[i%4] for j in range(6) if R[i,j]} for i in range(16)},(16,6),K)

from exact_multivariate_hilbert import hilbert
kind=sys.argv[1] if len(sys.argv)>1 else 'darboux'
sv=(pp+mm)/2;tv=(pp-mm)/2;hv=s.Rational(1,64)-pp*pp/4;kv=s.Rational(1,64)-mm*mm/4
change=s.Matrix([[1,0,0,0],[0,1/sv,0,0],[hv/sv,-1/sv,1,0],[kv/sv,-1/sv,0,1]]) if kind=='darboux' else s.eye(4)
Zchange=DomainMatrix.from_Matrix(s.kronecker_product(change,change)).convert_to(K);RDM=Zchange*RDM
rows,piv=RDM.transpose().rref();assert len(piv)==6
rr=rows.transpose().to_dod();rels=[[(i//4,i%4,rr[i][j]) for i in rr if j in rr[i] and rr[i][j]] for j in range(6)]
print('BOUNDARY A0 START',kind,flush=True)
dims,steps=hilbert(rels,K,7);print('BOUNDARY A0 RESULT',dims,flush=True)
json.dump({'scope':'generic A0 boundary','basis':str(change),'dimensions':dims,'steps':steps},open('work/s4_195_boundary_A0_'+kind+'.json','w'),indent=2)
