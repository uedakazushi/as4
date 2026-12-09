"""Complete remaining transverse chart and full rank-two-added Segre projection."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_segre_split_isotropic import x,g,k,A,B,D,F,R,symbolic_relation_rank
from verify_cy_two_commutators_disjoint_segre import PBW_check

p,q,rho,r=s.symbols('p q rho r')
def semi(pp,qq,extra=0):
 pp,qq,extra=map(s.sympify,(pp,qq,extra));out={v:s.Integer(0) for v in x}
 out.update({x[14]:pp-qq,x[5]:qq,x[9]:extra,g:s.Rational(1,8)-2*pp*qq});return out

def jordan(kk,extra=0):
 kk=s.sympify(kk);out={v:s.Integer(0) for v in x};out.update({x[14]:kk,x[5]:-kk/2,x[3]:1,x[9]:s.sympify(extra),g:s.Rational(1,8)+kk*kk/2});return out

def clean(kind,z):
 z=s.sympify(z)
 def w(i,j):return s.eye(16)[:,4*i+j]
 if kind=='C':
  rhs=[-w(0,1),z*w(0,2),-w(0,3)/z,w(1,2)/z,-z*w(1,3),w(2,3)+w(0,1)]
 elif kind in ['D','E']:
  rhs=[w(0,1)/z**2,z*w(0,2),z*w(0,3)+w(0,2),w(1,2)/z,w(1,3)/z-w(1,2)/z**2,w(2,3)+(w(0,1) if kind=='E' else s.zeros(16,1))]
 else:raise ValueError(kind)
 return s.Matrix.hstack(*[w(*ij)-rr for ij,rr in zip([(1,0),(2,0),(3,0),(2,1),(3,1),(3,2)],rhs)])

def main():
 root=Path(__file__).resolve().parents[1]
 H=B[:4,1:5];J4=2*A
 difference=(H*J4*H.T-H.T*J4*H).applyfunc(s.expand)
 target=s.diag(2*x[14]*s.Matrix([[x[0],x[1]],[x[1],x[2]]]),-2*x[14]*s.Matrix([[x[4],x[7]],[x[7],x[8]]]))
 assert difference==target
 # Complete semisimple residual formulas.
 ss=semi(p,q);ss.update({v:v for v in x[9:14]});kk=p-q;gg=s.Rational(1,8)-2*p*q
 bb=B[4,:].subs(ss);target=s.zeros(6)
 for i in range(6):target[0,i]+=gg/kk*bb[i];target[i,0]+=gg/kk*bb[i]
 res=(D.subs(ss)-target).applyfunc(s.factor)
 for j,vv,pp in [(1,x[10],q),(2,x[11],p),(3,x[12],q),(4,x[13],p)]:
  assert s.cancel(res[0,j]-vv*(16*pp*pp-1)/(8*kk))==0
 assert s.cancel(res[0,0]-4*(x[10]*x[13]-x[11]*x[12])+2*gg*x[9]/kk)==0
 # The Jordan residual forces all mixed b coefficients off resonance, and gamma*x9=0.
 jj=jordan(k);jj.update({v:v for v in x[9:14]});bb=B[4,:].subs(jj);tar=s.zeros(6)
 for i in range(6):tar[0,i]+=(s.Rational(1,8)+k*k/2)/k*bb[i];tar[i,0]+=(s.Rational(1,8)+k*k/2)/k*bb[i]
 jr=(D.subs(jj)-tar).applyfunc(s.factor)
 zcross=s.Matrix(x[10:14]);lin=s.Matrix([jr[0,j] for j in range(1,5)]).jacobian(zcross)
 assert s.factor(lin.det())==(2*k-1)**4*(2*k+1)**4/(4096*k**4)
 # Single resonance gives a directed triangle of actual relations.
 boundary=semi(s.Rational(1,4),q);boundary.update({x[11]:x[11],x[13]:x[13]})
 RR=R.subs(boundary).applyfunc(s.cancel);assert RR[:,1]==s.eye(16)[:,12] and RR[:,3]==s.eye(16)[:,7] and RR[:,5]==s.eye(16)[:,1]
 # Double and Jordan resonances: polynomial matrices give a uniform A3>=22.
 bounds=[]
 for name,ss,variables in [('double',semi(s.Rational(1,4),-s.Rational(1,4)),x[10:14]),('Jordan',jordan(s.Rational(1,2)),(x[10],x[12]))]:
  ss.update({v:v for v in variables});ss[x[9]]=4*(ss[x[10]]*ss[x[13]]-ss[x[11]]*ss[x[12]])
  RR=R.subs(ss,simultaneous=True);assert all(not s.denom(s.cancel(v)).free_symbols for v in RR)
  rep=symbolic_relation_rank(RR,3,variables);assert rep['generic_rank']==42;rep['name']=name;bounds.append(rep)
 # Regularity and all-special-value first-flattening minors.
 FF=F.subs(semi(p,q));RR=R.subs(semi(p,q));quantum=PBW_check(RR,[0,1,2,3])
 W=s.Matrix(4,64,list(F.subs(semi(p,q,x[9]))));minor=s.factor(W[:,[27,11,7,6]].det())
 assert s.expand(minor-(4*p-1)*(4*p+1)**3*(4*q-1)**3*(4*q+1)/4096)==0
 W=s.Matrix(4,64,list(F.subs(jordan(k,x[9]))));jminor=s.factor(W[:,[27,11,7,6]].det())
 assert s.expand(jminor-(2*k-1)**2*(2*k+1)**6/4096)==0
 # Exact generator changes from normalized cyclic tops to the three clean displays.
 pc=(r-1)/(4*(r+1));qc=(r+1)/(4*(r-1));kc=s.cancel(pc-qc)
 kd=(1+rho)/(2*(1-rho));alpha=s.cancel(8/(1+2*kd)**2)
 configurations=[('C',r,semi(pc,qc,1),s.diag(2/kc,1,1,1)),('D',rho,jordan(kd),s.diag(1,1,alpha,1)),('E',s.I,jordan(s.I/2,1),s.diag(-16,1,-4*s.I,1))]
 lead=[4,8,12,9,13,14];reports=[]
 for name,z,ss,change in configurations:
  RC=clean(name,z);RO=R.subs(ss).applyfunc(s.cancel);RN=(RO*RO[lead,:].inv()).applyfunc(s.cancel)
  image=s.kronecker_product(change,change)*RC
  assert (image-RN*image[lead,:]).applyfunc(s.cancel)==s.zeros(16,6),name
  reports.append({'name':name,'PBW':PBW_check(RC,[0,1,2,3]),'generator_change':str(change)})
 # Parameter isomorphisms in the actual clean generators.
 def preserves(Rold,Rnew,actual):
  image=s.kronecker_product(actual,actual)*Rnew
  assert (image-Rold*image[lead,:]).applyfunc(s.cancel)==s.zeros(16,6)
 swap=s.Matrix([[0,1],[1,0]])
 preserves(clean('C',r),clean('C',1/r),s.diag(swap,s.diag(1,-1)))
 preserves(clean('C',r),clean('C',-1/r),s.diag(s.diag(1,-1),swap))
 preserves(clean('D',rho),clean('D',1/rho),s.diag(swap,s.diag(-1/rho**2,1)))
 preserves(clean('E',s.I),clean('E',-s.I),s.diag(swap,s.I*s.eye(2)))
 # Complete stabilizers, including the enhanced additive-family points r²=-1.
 u,v,t,w,z=s.symbols('u v t w z',nonzero=True)
 preserves(clean('C',r),clean('C',r),s.diag(u,v,t,u*v/t))
 Q=s.Matrix([[t,w],[z,(u*v+w*z)/t]])
 Q0=s.Matrix([[0,w],[-u*v/w,z]])
 for rr in [s.I,-s.I]:
  for QQ in [Q,Q0]:preserves(clean('C',rr),clean('C',rr),s.diag(s.diag(u,v),QQ))
 preserves(clean('D',rho),clean('D',rho),s.diag(s.diag(u,v),s.Matrix([[t,w],[0,t]])))
 preserves(clean('E',s.I),clean('E',s.I),s.diag(s.diag(u,t*t/u),s.Matrix([[t,w],[0,t]])))
 # The quantum parameter identifications from both allowed block transformations.
 for P,Q,pp,qq in [(swap,s.eye(2),-p,-q),(s.eye(2),swap,-q,-p)]:
  G=s.diag(P,Q);TT=s.kronecker_product(G,G)
  assert (TT*F.subs(semi(p,q))*TT.T-G.det()*F.subs(semi(pp,qq))).applyfunc(s.expand)==s.zeros(16)
 report={'status':'PASS','scope':'U=<ac,ad,bc,bd,ab>, k!=0 and gamma!=1/8; completes the remaining transverse chart.',
 'quantum':{'domain':'pq!=0, p!=q, p,q!=+-1/4','identifications':'(p,q)~(q,p)~(-p,-q)~(-q,-p)','PBW':quantum,'first_flattening_minor':str(minor),'automorphisms':'Diagonal Gm^4 if p+q!=0; diag(r,t,Q) with Q in GL2 if p+q=0.'},
 'new_clean_displays':reports,'parameter_domains':{'C':'r!=0,+1,-1; r~ -r~1/r~ -1/r','D':'rho!=0,+1,-1; rho~1/rho','E':'one isolated type, displayed at rho=i'},
 'full_automorphisms':{'C_r_squared_not_minus1':'diag(u,v,t,w), u*v=t*w','C_r_squared_minus1':'diag(u,v,Q), det(Q)=u*v','D':'diag(u,v, [[t,w],[0,t]])','E':'diag(u,t²/u, [[t,w],[0,t]])'},
 'Jordan_first_flattening_minor':str(jminor),'boundary_uniform_rank_certificates':bounds,
 'single_resonance_obstruction':'Actual relations ab,bd,da form a directed cycle.',
 'consequence':'Together with verifiers156 and157, the rank-two-added disjoint Segre marked projection is fully classified; thirteen of the sixteen rank-four marked projections remain unclassified.',
 'limitations':['Other marked projections, rank-five systems, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_segre_split_nonisotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all remaining split-Segre transverse candidates, two clean families and one isolated type, all boundaries and automorphisms')
if __name__=='__main__':main()
