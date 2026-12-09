"""S4_12 isotropic external branch; full classification and fifth-degree obstructions."""
from pathlib import Path
from itertools import combinations
import json
import sympy as s
from verify_cy_one_commutator_square_split_transverse import x,g,A,B,D,U,K,Km,F,PBW_check
ss,aa,bb,cc=s.symbols('ss aa bb cc');u,v,w,z=s.symbols('u v w z',nonzero=True)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),K[0],U[:,4]+g/ss*K[5])
base={**{xx:0 for xx in x},x[9]:ss,g:s.Rational(1,8)}
imagea={**base,x[0]:aa,x[1]:bb,x[2]:cc}
imageb={**base,x[5]:ss,x[4]:aa,x[7]:bb,x[8]:cc}
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
from verify_x_full22 import exact_hilbert_from_coefficients

theta=s.symbols('theta')
CASES={'a0':('a',(0,0,0)),'a1':('a',(1,0,0)),'a2':('a',(1,0,1)),
 'b0':('b',(0,0,0)),'b1':('b',(1,0,0)),'b2':('b',(1,0,1)),
 'b3':('b',(0,1,0)),'b4':('b',(1,1,0)),'b5':('b',(1,1,theta))}
def normal(name):
 side,abc=CASES[name];sub=imagea if side=='a' else imageb
 return {xx:s.sympify(vv).subs(dict(zip([aa,bb,cc],abc)),simultaneous=True) for xx,vv in sub.items()}

def main():
 root=Path(__file__).resolve().parents[1];JJ=2*A;target=s.zeros(6);target[0,5]=target[5,0]=s.Rational(1,8)
 reports=[];actions=[]
 def covariance(Fsource,P0,Q0,Ftarget=None):
  if Ftarget is None:Ftarget=Fsource
  Z=s.kronecker_product(s.diag(P0,Q0),s.diag(P0,Q0))
  assert (Z*Fsource*Z.T-P0.det()*Q0.det()*Ftarget).applyfunc(s.cancel)==s.zeros(16)
 for name,sub in [('a',imagea),('b',imageb)]:
  H=B[:4,1:5].subs(sub);T=H*JJ
  assert H.T*JJ*H==s.zeros(4)
  assert (H-H.T)*JJ==s.diag(-ss,ss,-ss,ss)
  assert s.trace(T)==0
  assert (D.subs(sub)-target).applyfunc(s.expand)==s.zeros(6)
  RR=R.subs(sub);FF=F.subs(sub);pbw=PBW_check(RR,[0,1,2,3]);lead=[4,8,12,9,13,14]
  RN=(RR*RR[lead,:].inv()).applyfunc(s.cancel)
  assert (FF-RN*FF[lead,:]).applyfunc(s.cancel)==s.zeros(16)
  minor=s.Matrix(4,64,list(FF))[:,[0,1,6,7]].det()
  assert s.cancel(minor-ss*ss*(1-16*ss*ss)/64)==0
  reports.append({'image':name,'universal_PBW':pbw,'first_flattening_minor':'s^2*(1-16*s^2)/64'})
  P=s.Matrix([[u,v if name=='a' else 0],[0,w]])
  for ep,Q in [(1,s.diag(z,u*u/z)),(-1,s.Matrix([[0,z],[u*u/z,0]]))]:
   if name=='a':
    coords=(aa*z*z/(u*w),(bb*u-ss*v)/w,cc*u**3/(w*z*z)) if ep==1 else (-cc*z*z/(u*w),(-bb*u+ss*v)/w,-aa*u**3/(w*z*z))
   else:
    coords=(aa*w*z*z/u**3,bb*w/u,cc*u*w/(z*z)) if ep==1 else (-cc*w*z*z/u**3,-bb*w/u,-aa*u*w/(z*z))
   replace={aa:coords[0],bb:coords[1],cc:coords[2],ss:ep*ss}
   covariance(FF,P,Q,FF.subs(replace,simultaneous=True))
   actions.append({'image':name,'component':ep,'coordinates':[str(vv) for vv in coords]})
 # All stabilizers, including the fourth-root components when A=C=1 and B=0.
 for name in CASES:
  FF=F.subs(normal(name))
  if name in ['a0','b0']:covariance(FF,s.diag(u,w),s.diag(z,u*u/z))
  elif name=='a1':covariance(FF,s.diag(u,z*z/u),s.diag(z,u*u/z))
  elif name=='b1':covariance(FF,s.diag(u,u**3/(z*z)),s.diag(z,u*u/z))
  elif name=='b3':covariance(FF,u*s.eye(2),s.diag(z,u*u/z))
  elif name in ['b4','b5']:
   for ep in [1,-1]:covariance(FF,u*s.eye(2),ep*u*s.eye(2))
  else:
   for rho in [s.Integer(1),s.Integer(-1),s.I,-s.I]:
    covariance(FF,s.diag(u,rho*rho*u),s.diag(rho*u,u/rho))
  if name in ['a0','b0']:
   covariance(FF,s.eye(2),s.Matrix([[0,1],[1,0]]),FF.subs(ss,-ss))
  elif name in ['a2','b2','b3']:
   covariance(FF,s.diag(1,-1),s.Matrix([[0,1],[1,0]]),FF.subs(ss,-ss))
  elif name=='b5':
   Fs=FF.subs(theta,u*u/(z*z))
   covariance(Fs,s.diag(u,-u),s.Matrix([[0,z],[u*u/z,0]]),Fs.subs(ss,-ss))
 excluded=[]
 for name in ['a0','a1','b0','b1','b3','b4']:
  for ep in ([1,-1] if name in ['a1','b1','b4'] else [1]):
   rb=R.subs(normal(name)).subs(ss,s.Rational(ep,4));degree=3 if name in ['a0','b0','b3'] else 4
   rep=symbolic_relation_rank(rb,degree,[])
   assert rep['uniform_dimension_lower_bound']>s.binomial(degree+3,3)
   excluded.append({'name':name,'s':str(s.Rational(ep,4)),**rep})
 high=[]
 for name in ['a2','b2','b5']:
  rb=R.subs(normal(name)).subs(ss,s.Rational(1,4));K0=s.QQ.frac_field(theta) if name=='b5' else s.QQ
  rels=[[(i//4,i%4,K0.from_sympy(s.cancel(vv))) for i,vv in enumerate(rb[:,j]) if vv!=0] for j in range(6)]
  dims,stages=exact_hilbert_from_coefficients(rels,K0,5)
  assert dims==[1,4,10,20,35,61 if name=='a2' else 57]
  assert all(not s.denom(vv).free_symbols for vv in rb)
  high.append({'name':name,'field':str(K0),'dimensions':dims,'incremental_stages':stages,'full_degree_five_matrix_shape':[1536,1024],'full_generic_rank':1024-dims[5],'uniform_degree_five_dimension_lower_bound':dims[5]})
 report={'status':'PASS','scope':'S4_12, external b=s[ab], s!=0, gamma=1/8 (delta=0).',
 'image_reduction':'rank T=2; E=im T is maximal J-isotropic, K-invariant, and tr(K|E)=0. Hence E=ell tensor L2, with ell=a or b under the marked Borel group.',
 'universal_regularity':reports,'normal_forms':{name:{'image':side,'coefficients':[str(vv) for vv in coords]} for name,(side,coords) in CASES.items()},
 'regularity_iff':'s!=0,+1/4,-1/4; theta!=0 in b5',
 'full_group_actions':actions,'isomorphisms':{'a1,b1,b4':'Exact s only.','a0,a2,b0,b2,b3':'s~-s','b5':'(s,theta)~(-s,theta), theta!=0'},
 'automorphisms':'All nine stabilizers in the theorem, including every fourth-root component; verified on the full top.',
 'low_degree_boundary_exclusions':excluded,'fifth_degree_boundary_exclusions':high,
 'external_projection_complete':'Together with 166 and 167, every actual commutator in Lambda^2(L1)+Lambda^2(L2) is classified.',
 'limitations':['Crossed-commutator charts in S4_12 remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_isotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_12 isotropic external chart; nine families, all stabilizers, third/fourth/fifth-degree resonance exclusions; full external classification')

if __name__=='__main__':main()
