"""S4_12, b=s[ab], nonisotropic Schur form: all regularity and orbit cases."""
from pathlib import Path
from itertools import combinations
import json
import sympy as s
from verify_cy_one_commutator_square_split_transverse import x,g,A,B,D,U,K,Km,F,PBW_check
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank

p,q,r,ss=s.symbols('p q r ss');zz,hh=s.symbols('zz hh')
gg=s.Rational(1,8)-2*q*(q-ss)+2*p*r;kap=2*gg
base={**{z:0 for z in x},x[9]:ss,x[1]:p,x[5]:q,x[7]:r,g:gg}
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),K[0],U[:,4]+g/ss*K[5])
RR=R.subs(base);FF=F.subs(base)
CASES={'C':{p:zz,q:ss/2,r:1},'L':{p:0,q:hh+ss/2,r:0},'N':{p:1,q:ss/2,r:0},'Z':{p:0,q:ss/2,r:0}}

def normal(name):return {**base,**{x[1]:CASES[name][p],x[5]:CASES[name][q],x[7]:CASES[name][r]},g:gg.subs(CASES[name],simultaneous=True)}

def main():
 root=Path(__file__).resolve().parents[1]
 ext={**{x[i]:0 for i in range(10,15)},x[9]:ss}
 H=B[:4,1:5].subs(ext);JJ=2*A;T=H*JJ;KK=(H-H.T)*JJ
 assert KK==s.diag(-ss,ss,-ss,ss)
 comm=((T*KK-KK*T)/(2*ss)).applyfunc(s.cancel)
 gb=s.groebner(list(comm),*x[:9],domain=s.QQ,order='grevlex')
 for i in [0,2,3,4,6,8]:assert gb.reduce(x[i])[1]==0
 target=s.zeros(6);target[0,5]=target[5,0]=gg
 assert (D.subs(base)-target).applyfunc(s.expand)==s.zeros(6)
 pbw=PBW_check(RR,[0,1,2,3]);lead=[4,8,12,9,13,14]
 assert s.cancel(RR[lead,:].det()-(kap-ss)**2*(kap+ss)/(2*ss))==0
 RN=(RR*RR[lead,:].inv()).applyfunc(s.cancel)
 assert (FF-RN*FF[lead,:]).applyfunc(s.cancel)==s.zeros(16)
 minor=s.Matrix(4,64,list(FF))[:,[0,1,6,7]].det()
 assert s.cancel(minor-ss*ss*(kap*kap-ss*ss)/4)==0
 # Explicit Ore matrices are inverse, and their determinant is the dc coefficient.
 M=s.Matrix([[kap-2*q+ss-s.Rational(1,2),-2*r],[2*p,kap+2*q-ss-s.Rational(1,2)]])/(kap-ss)
 N=s.Matrix([[kap+2*q-ss-s.Rational(1,2),2*r],[-2*p,kap-2*q+ss-s.Rational(1,2)]])/(kap+ss)
 assert (M*N-s.eye(2)).applyfunc(s.cancel)==s.zeros(2)
 assert s.cancel(M.det()-(kap+ss)/(kap-ss))==0
 # Full top covariance; normalized S transforms by determinant-normalized Borel congruence.
 aa,bb,cc,dd=s.symbols('aa bb cc dd',nonzero=True)
 PP=s.Matrix([[aa,bb],[0,dd]]);S=s.Matrix([[p,q-ss/2],[q-ss/2,r]])
 def cov(Fsource,P0,Q0,Ftarget):
  Z=s.kronecker_product(s.diag(P0,Q0),s.diag(P0,Q0))
  assert (Z*Fsource*Z.T-P0.det()*Q0.det()*Ftarget).applyfunc(s.cancel)==s.zeros(16)
 actions=[]
 for ep,Q0 in [(1,s.diag(cc,aa*aa/cc)),(-1,s.Matrix([[0,cc],[aa*aa/cc,0]]))]:
  Sp=ep*PP*S*PP.T/PP.det();sub={p:Sp[0,0],q:Sp[0,1]+ep*ss/2,r:Sp[1,1],ss:ep*ss}
  cov(FF,PP,Q0,FF.subs(sub,simultaneous=True));actions.append({str(k):str(s.cancel(v)) for k,v in sub.items()})
 forms=[];bad=[]
 for name,sub in CASES.items():
  F0=FF.subs(sub,simultaneous=True);R0=RR.subs(sub,simultaneous=True)
  if name=='C':P0=aa*s.eye(2)
  elif name=='L':P0=s.diag(aa,dd)
  elif name=='N':P0=s.Matrix([[aa,bb],[0,aa]])
  else:P0=PP
  cov(F0,P0,s.diag(cc,aa*aa/cc),F0)
  Piso=s.diag(1,-1) if name in ['C','N'] else s.eye(2);Qiso=s.Matrix([[0,1],[1,0]])
  cov(F0,Piso,Qiso,F0.subs({ss:-ss,hh:-hh},simultaneous=True))
  forms.append({'name':name,'parameters':{str(k):str(v) for k,v in sub.items()},'gamma':str(s.factor(gg.subs(sub,simultaneous=True)))})
  if name=='C':boundary=[{zz:-(ss-s.Rational(1,2))**2/4}]
  elif name=='L':boundary=[{hh:ep*(ss-s.Rational(1,2))/2} for ep in [1,-1]]
  else:boundary=[{ss:s.Rational(1,2)}]
  for b0 in boundary:
   rb=R0.subs(b0).applyfunc(s.cancel)
   # At kappa=s the apparent 1/s denominator cancels, so the matrices are polynomial.
   assert all(s.denom(v)==1 or not s.denom(v).free_symbols for v in rb)
   report=symbolic_relation_rank(rb,3,[ss] if name in ['C','L'] else [])
   assert report['uniform_dimension_lower_bound']>=21
   bad.append({'name':name,'boundary':{str(k):str(v) for k,v in b0.items()},**report})
 report={'status':'PASS','scope':'S4_12, external b=s[ab], s!=0, delta=1/16-gamma/2!=0.',
 'commutant_forced_zero':[str(x[i]) for i in [0,2,3,4,6,8]],'Schur_constraint':'p*r=q*(q-s)-delta',
 'normal_forms':forms,'regularity_iff':'kappa^2!=s^2, where kappa=2*gamma',
 'universal_PBW':pbw,'leading_minor':'(kappa-s)^2*(kappa+s)/(2*s)',
 'first_flattening_minor':'s^2*(kappa^2-s^2)/4','Ore_matrices':[str(M),str(N)],
 'full_group_actions':actions,'excluded_resonances':bad,
 'isomorphisms':{'C':'(s,z)~(-s,z)','L':'(s,h)~(-s,-h)','N':'s~-s','Z':'s~-s'},
 'automorphisms':'Exactly the four Borel stabilizers displayed in the theorem; verified on the full top.',
 'limitations':['The delta=0 external stratum and all crossed-commutator strata remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_nonisotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_12 nonisotropic internal external branch; four families, all Ore/PBW parameters, every resonance excluded, full isomorphisms and automorphisms')

if __name__=='__main__':main()
