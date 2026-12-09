"""Complete curvilinear length4 one-point projection in zero-commutator CY.

All21 mixed coefficients and the full marked stabilizer are covered.
The two regular representatives use a finite right Koszul flag, not just
low-degree Hilbert agreement. All arithmetic is exact.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K as WEDGES,product_basis,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import hilbert

def setup():
 a,b,c,d=Y;qs=[a*c-b*b,a*d-b*c,b*d,c*c,c*d,d*d];U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*WEDGES);z=s.symbols('z:6');Q=-z[0]*z[5]+z[1]*z[4]-z[2]**2+z[2]*z[3];A=s.hessian(Q,z)/2;AP=s.hessian(-z[3]*z[5]+z[4]**2,z)/2
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)]);sol,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(U*A*U.T)),1));sol=sol.subs(dict.fromkeys(free,0));C=s.zeros(6)
 for v,(i,j) in zip(sol,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=v
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1;C-=C[0,5]*J
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(6) for kk in WEDGES]);lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(36)]);ker=s.Matrix.hstack(*lin.nullspace());assert ker.cols==21
 x=s.symbols('x:21');g=s.symbols('g');B=s.Matrix(6,6,ker*s.Matrix(x));D=(C+g*J-B.T*A.inv()*B).applyfunc(s.expand);R=U+Km*B.T*A.inv()
 return x,g,U,Km,A,AP,B,C,J,D,R

def flag_regularity(R):
 # Every entry is rational; the unused variable permits UnitLinear's common
 # fraction-field interface. No nonconstant pivot is permitted.
 dummy=s.symbols('unused');K=s.QQ.frac_field(dummy);linear=UnitLinear(K,[]);E,_,orth=linear.quotient(DomainMatrix.from_Matrix(R.T).convert_to(K));ee=E.to_dod();rels=[[(i//4,i%4,ee.get(i,{}).get(j,K.zero)) for i in range(16) if ee.get(i,{}).get(j,K.zero)] for j in range(10)]
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};hist={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  data={}
  for pre in range(dims[n-2]):
   for j,rel in enumerate(rels):
    row={}
    for i,k,c in rel:
     for jj,val in hist[n-1].get(4*pre+i,{}).items():row[4*jj+k]=row.get(4*jj+k,K.zero)+c*val
    row={j:v for j,v in row.items() if v}
    if row:data[10*pre+j]=row
  M=DomainMatrix(data,(10*dims[n-2],4*dims[n-1]),K);C,free,rep=linear.quotient(M);hist[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(rep)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in hist[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in [1,2,3]:
  M=s.Matrix([[K.to_sympy(evaluate(a+b).get(0,K.zero)) for b in bases[4-n]] for a in bases[n]]);det=M.det();assert det!=0;pairings.append({'degrees':[n,4-n],'matrix':str(M),'determinant':str(det)})
 edges={1:(0,1,0),3:(1,3,1),7:(3,7,2),15:(7,15,3)};ideals={};checks={};ireports={}
 for mask in [0,1,3,7,15]:
  ideals[mask]=[0];checks[mask]={};ireports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]];M=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K);C,free,rep=linear.quotient(M);checks[mask][n]=C;ideals[mask].append(rep['rank']);ireports[mask].append(rep)
  ideals[mask].append(0)
 for I,(J,KK,x) in edges.items():
  for y in range(4):
   if KK>>y&1:assert (DomainMatrix({0:evaluate((x,y))},(1,dims[2]),K)*checks[J][2]).is_zero_matrix
  for n in range(5):assert ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1]
 return {'ring':'QQ; all pivots nonzero rational constants','dimensions':dims,'bases':{str(n):[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'orthogonal_relations':orth,'quotient_reports':reports,'Frobenius_pairings':pairings,'ideal_Hilbert_vectors':ideals,'ideal_reports':ireports,'colon_edges':edges}

def main():
 x,g,U,Km,A,AP,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 u=s.symbols('u:4');al,be,ga=s.symbols('al be ga');P=s.Matrix([[u[0],0,0,0],[u[1],u[0]*al,0,0],[u[2],u[0]*be+u[1]*al,u[0]*al**2,0],[u[3],u[0]*ga+u[1]*be+u[2]*al,2*u[0]*al*be+u[1]*al**2,u[0]*al**3]]);PP=s.kronecker_product(P,P);S=lu*PP*U
 assert (PP*U-U*S).applyfunc(s.expand)==s.zeros(16,6)
 assert (S*A*S.T-u[0]**4*(al**8*A+al**6*(be**2-al*ga)*AP)).applyfunc(s.expand)==s.zeros(6)
 assert (S*AP*S.T-u[0]**4*al**10*AP).applyfunc(s.expand)==s.zeros(6) and s.factor(P.det())==u[0]**4*al**6
 p,q,r,t=s.symbols('p q r t');N=P.subs({u[0]:1,u[1]:p,u[2]:q,u[3]:r,al:1,be:t,ga:t*t});NN=s.kronecker_product(N,N);S=lu*NN*U;K=lk*NN*Km;BB=(S*B*K.T).applyfunc(s.expand)
 assert (K*C*K.T-C).applyfunc(s.expand)==s.zeros(6) and (K*J*K.T-J).applyfunc(s.expand)==s.zeros(6)
 positions=[(2,0),(2,1),(2,3),(2,4),(3,0),(3,1),(3,2),(3,3),(3,5),(4,0),(4,1),(4,2),(4,3),(4,4),(4,5),(5,0),(5,1),(5,2),(5,3),(5,4),(5,5)];images={x[i]:BB[j,k] for i,(j,k) in enumerate(positions)};assert (BB-B.subs(images,simultaneous=True)).applyfunc(s.expand)==s.zeros(6)
 assert images[x[0]]==x[0] and images[x[4]]==x[4]
 # Diagonal weights justify every nonzero normalization, and later force
 # alpha=1 for isomorphisms between the chosen representatives.
 scale=s.diag(1,al,al**2,al**3);SS=lu*s.kronecker_product(scale,scale)*U;KK=lk*s.kronecker_product(scale,scale)*Km;Bs=(SS*B*KK.T/al**8).applyfunc(s.cancel)
 for i,weight in [(0,-3),(1,-2),(2,-1),(6,-1),(7,-1),(10,-1),(15,-1)]:
  j,k=positions[i];assert s.cancel(Bs[j,k]-al**weight*x[i])==0
 assert (KK*C*KK.T-al**8*C).applyfunc(s.expand)==s.zeros(6) and (KK*J*KK.T-al**6*J).applyfunc(s.expand)==s.zeros(6)
 excluded=[]
 assert s.expand(D[0,0]+4*x[4]*(x[0]+x[4]))==0
 for branch in [0,-1]:
  base={x[0]:1,x[4]:branch};f1=images[x[1]].subs(base);f5=images[x[5]].subs(base);L,_=s.linear_eq_to_matrix([f1,f5],[p,t]);assert L.det()!=0
  assert s.diff(images[x[6]].subs(base),q)==(-s.Rational(1,2) if branch==0 else -s.Rational(3,2));assert s.diff(images[x[3]].subs(base),r)==-1
  base.update({x[1]:0,x[5]:0,x[6]:0,x[3]:0})
  for j,var in [(1,x[9]),(2,x[15]),(3,x[7]),(4,x[12]),(5,g)]:base[var]=s.solve(s.expand(D[0,j].subs(base,simultaneous=True)),var)[0]
  DD=D.subs(base,simultaneous=True).applyfunc(s.expand);variables=[y for y in x if y not in base];G=s.groebner(list(set(DD)-{s.S.Zero}),*variables,order='grevlex',domain=s.QQ);assert list(G)==[1];excluded.append({'stage':'x0_nonzero','x4':branch,'normalization':{str(k):str(v) for k,v in base.items()},'Groebner_basis':['1']})
 low={x[0]:0,x[4]:0};DD=D.subs(low).applyfunc(s.expand);assert s.expand(DD[0,2]+DD[0,3]-2*x[9]**2)==0;low[x[9]]=0;DD=D.subs(low).applyfunc(s.expand)
 assert DD[0,4]==2*x[1]*x[15];assert s.expand(DD[1,1]+4*x[5]*(x[1]+x[5]))==0
 for branch in [0,-1]:
  base={**low,x[1]:1,x[5]:branch,x[15]:0,g:0};L,_=s.linear_eq_to_matrix([images[x[2]].subs(base),images[x[6]].subs(base)],[p,t]);assert L.det()!=0
  base.update({x[2]:0,x[6]:0});DD=D.subs(base).applyfunc(s.expand);variables=[y for y in x if y not in base];G=s.groebner(list(set(DD)-{s.S.Zero}),*variables,order='grevlex',domain=s.QQ);assert list(G)==[1];excluded.append({'stage':'x1_nonzero','x5':branch,'Groebner_basis':['1']})
 low.update({x[1]:0,x[5]:0});k=x[10]-2*x[6];assert (R[:,5].subs(low)-tensor_quad(Y[3]**2)-2*k*Km[:,5]).applyfunc(s.expand)==s.zeros(16,1)
 for i in [2,6,7,10,15]:assert s.expand(images[x[i]].subs(low)-x[i])==0
 base={**low,x[10]:1+2*x[6],g:2*x[15]};DD=D.subs(base,simultaneous=True).applyfunc(s.expand)
 uv,vv,ww,ss=x[2],x[6],x[7],x[15];lead=[vv*(-2*ss+uv-vv+2),ss-(2*vv+1)*(uv+2),ww*(uv+ww),ss*(1-2*ww)-uv*vv+uv*ww-2*vv*ww+2*ww]
 actual=[f for f in set(DD)-{s.S.Zero} if f.free_symbols<={uv,vv,ww,ss}];GG=s.groebner(lead,uv,vv,ww,ss,domain=s.QQ);HH=s.groebner(actual,uv,vv,ww,ss,domain=s.QQ);assert GG==HH
 tuples=[(-s.Rational(5,2),-s.Rational(1,2),s.Rational(5,2),0),(-2,0,0,0),(-2,0,2,0),(-s.Rational(5,3),-s.Rational(1,7),0,s.Rational(5,21)),(-1,0,1,1)]
 normals={};candidate_reports=[]
 for n,vals in enumerate(tuples):
  sol=dict(zip([uv,vv,ww,ss],vals));assert all(s.expand(f.subs(sol))==0 for f in lead);v={a:s.sympify(b).subs(sol) for a,b in base.items()};v.update(sol)
  if n in [1,2]:
   QQ=D.subs(v).applyfunc(s.expand);variables=[y for y in x if y not in v];G=s.groebner(list(set(QQ)-{s.S.Zero}),*variables,order='grevlex',domain=s.QQ);assert list(G)==[1];candidate_reports.append({'branch':n,'leading':list(map(str,vals)),'Groebner_basis':['1']});continue
  pivot=x[12] if n==0 else x[16];pc=[s.Rational(5,2),s.Rational(20,21),2][[0,3,4].index(n)];assert s.expand(images[pivot].subs(v).subs(t,0)-pivot-pc*p)==0
  v[pivot]=0;QQ=D.subs(v).applyfunc(s.expand);variables=[y for y in x if y not in v];G=s.groebner(list(set(QQ)-{s.S.Zero}),*variables,order='grevlex',domain=s.QQ)
  qc=[-s.Rational(5,2),-s.Rational(40,21),-2][[0,3,4].index(n)];rc=[s.Rational(1,2),-s.Rational(4,7),-2][[0,3,4].index(n)]
  for expr in [images[pivot].subs(v).subs({p:0,t:0}),images[x[18]].subs(v).subs({p:0,t:0})-x[18]-qc*q,images[x[19]].subs(v).subs({p:0,t:0})-x[19]-rc*r]:
   assert all(G.reduce(coef)[1]==0 for coef in s.Poly(s.expand(expr),q,r).coeffs())
  v.update({x[18]:0,x[19]:0});QQ=D.subs(v).applyfunc(s.expand);variables=[y for y in x if y not in v];G0=s.groebner(list(set(QQ)-{s.S.Zero}),*variables,order='grevlex',domain=s.QQ);sol=s.solve(list(G0),variables,dict=True);assert len(sol)==1;v.update(sol[0]);assert D.subs(v)==s.zeros(6)
  RR=R.subs(v);normals[n]=(v,RR);candidate_reports.append({'branch':n,'leading':list(map(str,vals)),'normal_coefficients':{str(k):str(vv) for k,vv in v.items()},'full_orbit_gauge_coefficients':list(map(str,[pc,qc,rc]))})
 rels=[[(i//4,i%4,s.QQ.from_sympy(normals[0][1][i,j])) for i in range(16) if normals[0][1][i,j]] for j in range(6)];dims,steps=hilbert(rels,s.QQ,4);assert dims==[1,4,10,20,37]
 regular=[];autos=[]
 for n in [3,4]:
  v,RR=normals[n];regular.append({'branch':n,'relations':str(RR),'finite_dual':flag_regularity(RR)});F=RR*A*RR.T;assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
  params={}
  for ind,var in [(16,p),(18,q),(19,r)]:params[var]=s.factor(s.solve(s.expand(images[x[ind]].subs(v).subs(params)),var)[0])
  PN=N.subs(params).applyfunc(s.expand);assert (s.kronecker_product(PN,PN)*F*s.kronecker_product(PN,PN).T-F).applyfunc(s.expand)==s.zeros(16)
  infinitesimal=PN.diff(t).subs(t,0);assert infinitesimal**4==s.zeros(4);assert (PN-s.eye(4)-t*infinitesimal-t*t*infinitesimal**2/2-t**3*infinitesimal**3/6).applyfunc(s.expand)==s.zeros(4)
  autos.append({'branch':n,'unit_parameters':{str(k):str(v) for k,v in params.items()},'matrix':str(PN),'Lie_generator':str(infinitesimal),'full_group':'Gm x Ga, completeness from the full marked stabilizer and three unique gauge equations'})
 report={'status':'PASS','scope':'Complete zero-commutator CY curvilinear length4 one-point projection: exactly two isolated regular isomorphism classes, each with full graded automorphism group Gm x Ga.',
 'full_mixed_dimension':21,'full_mixed_matrix':str(B),'full_stabilizer':str(P),'marked_condition':'gamma=beta²/alpha; u0*alpha!=0','quadric_covariance':'Q -> u0^4*(alpha^8 Q+alpha^6*(beta²-alpha gamma)P); P -> u0^4 alpha^10 P',
 'empty_leading_charts':excluded,'remaining_leading_equations':list(map(str,lead)),'candidate_orbits':candidate_reports,'nonregular_branch0':{'dimensions':dims,'checks':steps},'regular_classes':regular,'automorphisms':autos,
 'isomorphism_completeness':'k=x10-2*x6 normalized to1 forces alpha=1; unipotents preserve all leading tuples, so branches3 and4 cannot be isomorphic. Full gauge and stabilizer covered in proof.',
 'limitations':['Only the curvilinear length4 one-point projection is completed. The other four finite-base pencil projections and CI(2,3), CI(2,4) remain.','Independent audit and full novelty search remain incomplete.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_curvilinear_four_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: full21 mixed coefficients and full marked stabilizer; all leading strata; two exact Koszul/Frobenius regular classes and full automorphism groups',flush=True)
if __name__=='__main__':main()
