"""Uniform five-coordinate reduction and external cubic for all both-external four-cross candidates."""
from pathlib import Path
import json,time
import sympy as s
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,Q
from exact_localized_quotients import FastDomain
from exact_precancelled_fractions import enable

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable()
 p0=ss+tt;m0=ss-tt;delta=ss*tt+hh-kk;gv=(2*kk*p0*p0-2*hh*m0*m0)/(ss*tt)
 assert s.expand(tt**2*Q[0,0]+ss**2*Q[5,5]-2*ss*tt*Q[0,5]+2*(g*ss*tt+2*hh*m0*m0-2*kk*p0*p0))==0
 q=Q.subs(g,gv)
 combinations=[tt*q[0,4]-kk*tt/ss*q[0,0]-ss*q[4,5]+kk*q[0,5],-tt/ss*q[0,0]+tt*q[0,2]+q[0,5]-ss*q[2,5],tt*q[0,3]-hh*tt/ss*q[0,0]-ss*q[3,5]+hh*q[0,5],-tt/ss*q[0,0]+q[0,5]]
 targets=[x[5]-m0/(kk*p0)*(x[7]-hh*x[6])-x[8]/kk-m0*delta/(ss*tt),
 x[1]-m0/(kk*p0)*(x[5]-hh*x[2]-ss)-x[6]/kk-m0*delta/(kk*ss*tt),
 x[3]-m0/(kk*p0)*(x[4]-hh*x[5]-hh*tt)-x[7]/kk-hh*m0*delta/(kk*ss*tt),
 x[0]-m0/(kk*p0)*(x[3]-hh*x[1])-(x[5]-m0)/kk-m0*delta/(kk*ss*tt)]
 assert all(s.cancel(a-2*kk*p0*b)==0 for a,b in zip(combinations,targets))
 p,m,tau,volume,q2,q4,q6,q7,q8=s.symbols('p m tau volume q2 q4 q6 q7 q8')
 K=FastDomain([p,m,tau,volume,q2,q4,q6,q7,q8]);P,M,Tau,G,X2,X4,X6,X7,X8=[K.from_sympy(a) for a in [p,m,tau,volume,q2,q4,q6,q7,q8]]
 S=(P+M)/2;T=(P-M)/2;H=G/8-Tau*P*P/4;k=G/8-Tau*M*M/4;L=M/(k*P)
 values={ss:S,tt:T,hh:H,kk:k,g:G,x[2]:X2,x[4]:X4,x[6]:X6,x[7]:X7,x[8]:X8}
 values[x[5]]=L*(X7-H*X6)+X8/k+M*(1-Tau)
 values[x[1]]=L*(values[x[5]]-H*X2-S)+X6/k+M*(1-Tau)/k
 values[x[3]]=L*(X4-H*values[x[5]]-H*T)+X7/k+H*M*(1-Tau)/k
 values[x[0]]=L*(values[x[3]]-H*values[x[1]])+(values[x[5]]-M*Tau)/k
 assert S*T+H-k==S*T*(1-Tau)
 assert G*S*T+2*H*M*M-2*k*P*P==K.zero
 variables=[*x[:9],ss,tt,hh,kk,g]
 def evaluate(expr):
  out=K.zero
  for powers,co in s.Poly(expr,*variables).terms():
   term=K.from_sympy(co)
   for var,n in zip(variables,powers):
    if n:term*=values[var]**int(n)
   out+=term
  return out
 coeff=[H*M,-M,-P];scalar=K.zero
 for i in range(3):
  for j in range(3):scalar+=coeff[i]*coeff[j]*evaluate(Q[2+i,2+j])
 obstruction=G*(8*G-1)-32*M*M*P*P*Tau*(Tau-1)**2
 assert scalar==S*T*obstruction/8
 # Independent direct check at m=0: no generic denominator is specialized.
 zm={ss:p/2,tt:p/2,kk:g/8,x[0]:64*x[8]/g**2,x[1]:8*x[6]/g,x[3]:8*x[7]/g,x[5]:8*x[8]/g}
 assert s.factor(Q[2,4].subs(zm,simultaneous=True)-(8*g-1)/8)==0
 report={'status':'PASS','scope':'Every normalized four-cross candidate b=(s,1,1,h,k,t), s*t*h*k!=0; p=s+t!=0 chosen using the actual P action.',
 'coordinates':'p=s+t, m=s-t, tau=1-(s*t+h-k)/(s*t); h=gamma/8-tau*p^2/4, k=gamma/8-tau*m^2/4.',
 'base_identity':'gamma*s*t+2*h*(s-t)^2-2*k*(s+t)^2=0',
 'linear_targets':list(map(str,targets)),'linear_witnesses':'The four combinations from194 equal 2*k*p times the four corrected targets, identically after the base identity.',
 'recursive_five_coordinate_chart':{str(v):str(values[v]) for v in [x[5],x[1],x[3],x[0]]},
 'complete_candidate_system':'Keep all15 entries Qij=0 with i,j in {0,2,3,4,5}, i<=j after the four substitutions. This is necessary and sufficient; no boundary equation is discarded.',
 'external_obstruction':'gamma*(8*gamma-1)=32*m^2*p^2*tau*(tau-1)^2',
 'uniform_witness':'(h*m,-m,-p) Q[2:5,2:5] (h*m,-m,-p)^T = s*t/8 * (gamma*(8*gamma-1)-32*m^2*p^2*tau*(tau-1)^2), after the recursive substitutions.',
 'consequences':['Every candidate has gamma!=0: at gamma=0, m=0 forces k=0; otherwise the cubic forces tau=0 or1. tau=0 forces h=k=0; tau=1 is decomposable and contradicts194.',
 'm=0 forces gamma=1/8, also directly by Q24=(8*gamma-1)/8.',
 'In the nondecomposable gamma=1/8 part with m!=0, tau=0 and h=k=1/64 are necessary. Existence is not asserted.'],
 'denominators':'Only s,t,h,k,p are inverted for the complete chart; no inversion of m,tau,tau-1 or gamma is used for the scalar identity.',
 'elapsed_seconds':time.monotonic()-start,'limitations':['The external cubic is necessary only. No regularity or complete nondecomposable classification is claimed.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_general_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete five-coordinate candidate reduction, uniform external cubic, nonzero volume and symmetric eighth-volume restriction',flush=True)
if __name__=='__main__':main()
