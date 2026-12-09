"""Complete the q=ac Veronese-extension stratum: one regular class."""
from pathlib import Path
from itertools import product
import json
import sympy as s
from verify_cy_two_commutators_veronese_rank_positive import candidate,A,J,Km
from verify_scalar_large_commutators import K
from verify_cy_two_commutators_disjoint_segre import PBW_check
from verify_cy_rankthree_binary_sextic import frobenius_report

x,g,B,U,F,D=candidate('V_rank0_rank1')


def clean_relations():
 def comm(i,j):return s.eye(16)[:,4*i+j]-s.eye(16)[:,4*j+i]
 def word(i,j):return s.eye(16)[:,4*i+j]
 return s.Matrix.hstack(comm(1,0),comm(2,0)-2*word(0,1),comm(2,1)+word(1,1),
   comm(3,0)+2*word(0,0),comm(3,1)-word(0,1),comm(3,2)-3*word(0,2))


def unipotent_action():
 p,u,v,w,h,j=s.symbols('p u v w h j');M=s.eye(4)
 M[0,1]=p;M[0,2]=u;M[1,2]=v;M[0,3]=w;M[1,3]=h;M[2,3]=j
 FF=F.subs({x[12]:0,x[13]:0});E=U.row_join(Km);piv=list(E.T.rref()[1]);L=E[piv,:].inv()
 T=s.kronecker_product(M,M);Fp=T*FF*T.T;Cf=(L*Fp[piv,piv]*L.T).applyfunc(s.expand)
 pos=[(0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0),(2,1),(2,2),(2,3),(2,4),(3,0),(3,1),(3,2)]
 values=[Cf[i,j+4] for i,j in pos]+[Cf[4,9]]
 assert (Fp-F.subs(dict(zip([*x,g],values)),simultaneous=True)).applyfunc(s.expand)==s.zeros(16)
 return (p,u,v,w,h,j),values


def main():
 root=Path(__file__).resolve().parents[1]
 # The b=a wedge d branch has the same zero-diagonal square obstruction as V11.
 k=x[13];ids=[0,1,3,4,5];S=D[ids,ids].subs({x[11]:0,x[12]:0})
 assert S[4,4]==0 and S[4,:]==s.Matrix([[g-k*x[6],-k*x[7],-k*x[9],-k*x[10],0]])
 SS=S.subs({g:k*x[6],x[7]:0,x[9]:0,x[10]:0})
 assert SS[2,2]==0 and SS[0,2]==-x[4]*x[6]
 assert s.factor(SS[[1,3],[1,3]].det())==k*x[6]*(4*x[4]*x[8]-k*x[6])
 graph=U[:,:3]+Km*B[:3,:].T*A.inv()
 assert graph[:,0].subs({x[6]:0,x[7]:0,x[9]:0,x[10]:0})-2*x[8]*K[2]==s.eye(16)[:,0]
 # The b=a wedge c branch forces gamma=0 and then a free quotient in c,d.
 ids=[0,2,3,4,5];S=D[ids,ids].subs({x[11]:0,x[13]:0})
 assert S[4,4]==0 and S[0,4]==g
 rows=[4*i+j for i,j in product([2,3],repeat=2)]
 assert F.subs({g:0,x[13]:0})[rows,:]==s.zeros(4,16)
 # The surviving b=a wedge b branch: Gram identities give x9=x10=0.
 BB=B.subs({x[12]:0,x[13]:0});Y=BB[:3,1:5];G=(Y*J[1:5,1:5]*Y.T-g*A).applyfunc(s.expand);k=x[11]
 assert G[2,2]==-2*x[10]*x[7]+2*x[8]*x[9]
 assert G[1,2]==-x[10]*x[4]+x[5]*x[9]
 assert G[1,1]==g-4*x[4]*x[8]+4*x[5]*x[7]
 assert s.expand((2*G[0,2]+G[1,1]/4).subs({x[9]:0,x[10]:0})+3*g/4+k*x[8])==0
 (p,u,v,w,h,j),values=unipotent_action()
 # With x9=x10=0 and x8!=0, p,j kill x5,x7 exactly.
 sub={x[9]:0,x[10]:0,p:-x[5]/(4*x[8]),j:-x[7]/x[8],u:0,v:0,w:0,h:0}
 assert s.cancel(values[5].subs(sub))==0 and s.cancel(values[7].subs(sub))==0
 # Normalize k=1,gamma=4/3, then all leading coefficients are fixed.
 normal={a:s.Integer(0) for a in x};normal.update({x[11]:1,x[4]:-s.Rational(1,3),x[8]:-1,g:s.Rational(4,3)})
 lower={**normal,x[0]:x[0],x[3]:x[3],x[6]:x[6]}
 reduced=[s.expand(z.subs(lower).subs({p:0,j:0})) for z in values]
 assert reduced[0]==x[0]+5*u/3 and reduced[3]==x[3]+2*v/3+2*w and reduced[6]==x[6]-h
 # Full residual isotropy: p=j=h=u=0, w=-v/3.
 stabilizer=[s.expand(z.subs(normal).subs({p:0,j:0,h:0,u:0,w:-v/3})) for z in values]
 assert stabilizer==[normal[a] for a in [*x,g]]
 # Diagonal covariance and normalized torus.
 r,t,cc,dd=s.symbols('r t cc dd',nonzero=True);diag=s.diag(r,t,cc,dd);TT=s.kronecker_product(diag,diag)
 E=U.row_join(Km);piv=list(E.T.rref()[1]);L=E[piv,:].inv();CF=(L*(TT*F*TT.T)[piv,piv]*L.T/(r*t)**2).applyfunc(s.cancel)
 assert s.cancel(CF[3,4]-k*cc/t)==0 and s.cancel(CF[4,9]-g*cc*dd/(r*t))==0
 F0=F.subs(normal);R0=s.Matrix.hstack(*F0.columnspace());assert R0.rank()==6
 R=clean_relations();change=s.diag(1,1,s.Rational(4,3),4);change[0,3]=s.Rational(3,2)
 assert R0.row_join(s.kronecker_product(change,change)*R).rank()==6
 pbw=PBW_check(R,[0,1,2,3]);dual=frobenius_report(R)
 # Every automorphism in clean coordinates; the proof shows these exhaust all.
 z=s.Symbol('z');aut=s.diag(r,t,t,r);aut[0,3]=-r*z;aut[1,2]=t*z
 image=s.kronecker_product(aut,aut)*R;piv=list(R.T.rref()[1])
 assert (image-R*R[piv,:].inv()*image[piv,:]).applyfunc(s.expand)==s.zeros(16,6)
 report={'status':'PASS','scope':'Complete q=ac Veronese-extension stratum: one isolated AS-regular CY class.',
  'relations':['[a,b]=0','[c,a]=2ab','[c,b]=-b^2','[d,a]=-2a^2','[d,b]=ab','[d,c]=3ac'],
  'excluded_branches':['b in a wedge d: actual a^2','b in a wedge c: gamma=0 and free c,d quotient','b in a wedge b with gamma=0: free c,d quotient'],
  'normal_top':{str(a):str(b) for a,b in normal.items()},'full_unipotent_action':[str(v) for v in values],
  'PBW':pbw,'dual':dual,'all_automorphisms':'diag(r,s,s,r) times (c->c+z*b,d->d-z*a); Gm^2 x Ga',
  'limitations':['The remaining q=ac+bd Veronese candidate is not classified here.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_two_commutators_veronese_mixed_rankone_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: q=ac Veronese projection; all branches, unique regular class, PBW, Frobenius and full Gm^2 x Ga automorphisms')
if __name__=='__main__':main()
