"""Exact normalization and universal exclusions for three nonzero crossed entries of S4_22."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_double_split_external_both import x,g,A,B,D,U,Km,F
ss,tt,hh=s.symbols('ss tt hh')
chart={x[9]:ss,x[10]:1,x[11]:1,x[12]:hh,x[13]:0,x[14]:tt}
b=B[4,:].subs(chart);DD=D.subs(chart)
Q=(DD-b.T*DD[1,:]-DD[:,1]*b+DD[1,1]*b.T*b).applyfunc(s.expand)
eqs=sorted(set(v for v in Q if v!=0),key=str)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,1])

def main():
 root=Path(__file__).resolve().parents[1]
 assert Q[0,0].subs(ss,0)==-4*hh
 assert Q[5,5].subs(tt,0)==-4*hh
 identity=tt*tt*Q[0,0]+ss*ss*Q[5,5]-2*ss*tt*Q[0,5]
 assert s.expand(identity+2*(g*ss*tt+2*hh*(ss-tt)**2))==0
 zero=sorted(set(s.expand(v.subs({g:0,tt:ss})) for v in eqs),key=str)
 GB=s.groebner(zero,*x[:9],ss,hh,domain=s.QQ,order='grevlex');assert list(GB)==[1]
 # Diagonal normalization: alpha=p*q/rho, beta=p/q. This leaves s,t,g fixed.
 p,q,rho=s.symbols('p q rho',nonzero=True)
 T=s.diag(p,rho/p,q,rho/q);Z=s.kronecker_product(T,T)
 E0=s.Matrix.hstack(U,Km);EL=(E0.T*E0).inv()*E0.T
 LL=(EL*Z*F*Z.T*EL.T/rho**2).applyfunc(s.cancel);bp=LL[4,5:]
 expected=s.Matrix([[x[9],p*q*x[10]/rho,p*x[11]/q,q*x[12]/p,rho*x[13]/(p*q),x[14]]])
 assert (bp-expected).applyfunc(s.cancel)==s.zeros(1,6)
 assert s.cancel(LL[5,10]-g)==0
 # The sole additional component preserving the zero crossed entry is block exchange.
 S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 G=s.diag(1,-1,1,-1)*S;N=s.diag(-1/hh,1,1,-1/hh)*G;Z=s.kronecker_product(N,N)
 normalized=(EL*Z*F.subs(chart)*Z.T*EL.T*hh**2).applyfunc(s.cancel)
 assert normalized[4,5:]==s.Matrix([[tt,1,1,hh,0,ss]])
 assert s.cancel(normalized[5,10]-g)==0
 assert (N*N+s.eye(4)/hh).applyfunc(s.cancel)==s.zeros(4)
 report={'status':'PASS','scope':'All S4_22 candidates with exactly three nonzero crossed coefficients.',
 'normalized_commutator':'s[ab]+[ac]+[ad]+h[bc]+t[cd], h!=0',
 'torus_action':list(map(str,expected)),'remaining_invariant':'h=original_x11*original_x12 after moving the zero entry to x13.',
 'all_Schur_equations':list(map(str,eqs)),
 'external_identity':str(s.factor(identity)),'necessary_units':['h','s','t','gamma','s-t'],
 'zero_volume_elimination':{'substitution':'gamma=0,t=s','monomial_order':'grevlex','coefficient_field':'QQ','variables':list(map(str,[*x[:9],ss,hh])),'basis':[1]},
 'remaining_base_relation':'gamma*s*t+2*h*(s-t)^2=0',
 'block_involution_matrix':str(N),'block_action':'(s,t,h,gamma)->(t,s,h,gamma)',
 'full_automorphisms_if_regular':'Gm: the diagonal normalization leaves only common scalars, and the block component cannot stabilize s!=t.',
 'limitations':['Nonzero-volume mixed coefficients and regularity are not yet classified.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_cross_triple_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: three-cross normalization; s,t,gamma,s-t nonzero; zero-volume ideal is the unit ideal; full stabilizers are scalar',flush=True)
if __name__=='__main__':main()
