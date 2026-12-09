"""S4_22: classify the entire nonisotropic single-external-commutator stratum."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_double_split_external_both import x,g,A,B,D,U,K,Km,F,PBW_check
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
p,q,r,ss=s.symbols('p q r ss');hh,dd=s.symbols('hh dd')
gg=s.Rational(1,8)-2*q*(q-ss)+2*p*r;kap=2*gg
base={**{z:0 for z in x},x[9]:ss,x[1]:p,x[5]:q,x[7]:r,g:gg}
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),K[0],U[:,4]+g/ss*K[5])
RR=R.subs(base);FF=F.subs(base)
CASES={'C':{p:1,q:hh+ss/2,r:dd},'N':{p:1,q:hh+ss/2,r:0},'Z':{p:0,q:hh+ss/2,r:0}}

def main():
 root=Path(__file__).resolve().parents[1]
 ext={**{x[i]:0 for i in range(10,15)},x[9]:ss}
 H=B[:4,1:5].subs(ext);JJ=2*A;T=H*JJ;star=JJ*T.T*JJ;KK=T-star
 assert KK==s.diag(-ss,ss,-ss,ss)
 delta=s.Rational(1,16)-g/2
 assert (star*T-delta*s.eye(4)+D.subs(ext)[1:5,1:5]*JJ/2).applyfunc(s.expand)==s.zeros(4)
 comm=((T*KK-KK*T)/(2*ss)).applyfunc(s.cancel)
 gb=s.groebner(list(comm),*x[:9],domain=s.QQ,order='grevlex')
 for i in [0,2,3,4,6,8]:assert gb.reduce(x[i])[1]==0
 target=s.zeros(6);target[0,5]=target[5,0]=gg
 assert (D.subs(base)-target).applyfunc(s.expand)==s.zeros(6)
 pbw=PBW_check(RR,[0,1,2,3]);lead=[4,8,12,9,13,14]
 assert s.cancel(RR[lead,:].det()-(kap-ss)**2*(kap+ss)/(2*ss))==0
 RN=(RR*RR[lead,:].inv()).applyfunc(s.cancel)
 assert (FF-RN*FF[lead,:]).applyfunc(s.cancel)==s.zeros(16)
 minor=s.Matrix(4,64,list(FF))[:,[4,6,7,17]].det()
 assert s.cancel(minor-ss*ss*(kap*kap-ss*ss)/4)==0
 M=s.Matrix([[kap-2*q+ss-s.Rational(1,2),-2*r],[2*p,kap+2*q-ss-s.Rational(1,2)]])/(kap-ss)
 N=s.Matrix([[kap+2*q-ss-s.Rational(1,2),2*r],[-2*p,kap-2*q+ss-s.Rational(1,2)]])/(kap+ss)
 assert (M*N-s.eye(2)).applyfunc(s.cancel)==s.zeros(2)
 assert s.cancel(M.det()-(kap+ss)/(kap-ss))==0
 aa,bb,cc=s.symbols('aa bb cc',nonzero=True);S=s.Matrix([[p,q-ss/2],[q-ss/2,r]])
 def cov(Fsource,P,Q,Ftarget):
  Z=s.kronecker_product(s.diag(P,Q),s.diag(P,Q))
  assert (Z*Fsource*Z.T-P.det()*Q.det()*Ftarget).applyfunc(s.cancel)==s.zeros(16)
 actions=[]
 for ep in [1,-1]:
  P=s.diag(aa,bb) if ep==1 else s.Matrix([[0,aa],[bb,0]])
  for eq in [1,-1]:
   Q=s.diag(cc,aa*bb/cc) if eq==1 else s.Matrix([[0,cc],[aa*bb/cc,0]])
   Sp=eq*P*S*P.T/P.det();sub={p:Sp[0,0],q:Sp[0,1]+eq*ss/2,r:Sp[1,1],ss:eq*ss}
   cov(FF,P,Q,FF.subs(sub,simultaneous=True));actions.append({'P_axis_sign':ep,'Q_axis_sign':eq,'parameters':{str(k):str(s.cancel(v)) for k,v in sub.items()}})
 forms=[];bad=[]
 for name,sub in CASES.items():
  F0=FF.subs(sub,simultaneous=True);R0=RR.subs(sub,simultaneous=True)
  P=aa*s.eye(2) if name!='Z' else s.diag(aa,bb)
  rho=aa*aa if name!='Z' else aa*bb
  cov(F0,P,s.diag(cc,rho/cc),F0)
  if name=='C':
   P=s.Matrix([[0,aa],[-aa*dd,0]]);cov(F0.subs(hh,0),P,s.diag(cc,-aa*aa*dd/cc),F0.subs(hh,0))
   cov(F0,P,s.diag(cc,-aa*aa*dd/cc),F0.subs(hh,-hh))
  elif name=='Z':
   P=s.Matrix([[0,aa],[bb,0]]);cov(F0,P,s.diag(cc,aa*bb/cc),F0.subs(hh,-hh))
  # A Q-axis swap combined with P=diag(1,-1) fixes normalized p and r.
  P=s.diag(1,-1);Q=s.Matrix([[0,1],[-1,0]])
  cov(F0,P,Q,F0.subs({ss:-ss,hh:-hh},simultaneous=True))
  boundary=[{dd:hh*hh-(ss-s.Rational(1,2))**2/4}] if name=='C' else [{hh:ep*(ss-s.Rational(1,2))/2} for ep in [1,-1]]
  for b0 in boundary:
   rb=R0.subs(b0).applyfunc(s.cancel)
   assert all(not s.denom(v).free_symbols for v in rb)
   rep=symbolic_relation_rank(rb,3,[ss,hh] if name=='C' else [ss]);assert rep['uniform_dimension_lower_bound']>=21
   bad.append({'name':name,'boundary':{str(k):str(v) for k,v in b0.items()},**rep})
  forms.append({'name':name,'parameters':{str(k):str(v) for k,v in sub.items()},'gamma':str(s.factor(gg.subs(sub,simultaneous=True)))})
 report={'status':'PASS','scope':'S4_22 external b=s[ab], s!=0, delta=1/16-gamma/2!=0.',
 'commutant_forced_zero':[str(x[i]) for i in [0,2,3,4,6,8]],'Schur_constraint':'p*r=q*(q-s)-delta',
 'normal_forms':forms,'regularity_iff':'kappa^2!=s^2, kappa=s^2+4*(p*r-h^2)+1/4=2*gamma',
 'PBW':pbw,'leading_minor':'(kappa-s)^2*(kappa+s)/(2*s)',
 'first_flattening_minor':{'columns':[4,6,7,17],'determinant':'s^2*(kappa^2-s^2)/4'},
 'Ore_matrices':[str(M),str(N)],'all_marked_group_actions':actions,'excluded_resonances':bad,
 'all_isomorphisms':{'C':'(s,h,d)~(epsilon*s,eta*h,d), epsilon,eta independently +/-1; d!=0.',
 'N':'(s,h)~(-s,-h).','Z':'(s,h)~(epsilon*s,eta*h), epsilon,eta independently +/-1.'},
 'automorphisms':'C,N: scalar first block and arbitrary diagonal second block with equal product; C at h=0 additionally P=[[0,a],[-a*d,0]], Q=diag(c,-a^2*d/c). Z: all diagonal blocks with equal product; h=0 also first-block anti-diagonal.',
 'limitations':['The isotropic single-external chart and all crossed charts remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_nonisotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_22 nonisotropic single external; three complete families, all regularity boundaries and full automorphisms',flush=True)
if __name__=='__main__':main()
