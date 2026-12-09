"""Complete zero-commutator CY projection with curvilinear base partition 3+1.
All mixed coefficients, all marked coordinate changes, every boundary, and
regularity of the unique remaining orbit are checked with exact arithmetic.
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
 a,b,c,d=Y;qs=[a*c-b*b,b*c,c*c,a*d,b*d,c*d];U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*WEDGES);z=s.symbols('z:6');Q=-z[0]*z[5]-z[1]*z[4]+z[2]*z[3];A=s.hessian(Q,z)/2;AP=s.hessian(-z[1]*z[5]+z[2]*z[4],z)/2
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
 edges={1:(0,1,0),3:(1,3,1),11:(3,11,3),15:(11,15,2)};ideals={};checks={};ireports={}
 for mask in [0,1,3,11,15]:
  ideals[mask]=[0];checks[mask]={};ireports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]];M=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K);C,free,rep=linear.quotient(M);checks[mask][n]=C;ideals[mask].append(rep['rank']);ireports[mask].append(rep)
  ideals[mask].append(0)
 for I,(J,KK,x) in edges.items():
  for y in range(4):
   if KK>>y&1:assert (DomainMatrix({0:evaluate((x,y))},(1,dims[2]),K)*checks[J][2]).is_zero_matrix
  for n in range(5):assert ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1]
 return {'ring':'QQ; all pivots nonzero rational constants','dimensions':dims,'bases':{str(n):[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'orthogonal_relations':orth,'quotient_reports':reports,'Frobenius_pairings':pairings,'ideal_Hilbert_vectors':ideals,'ideal_reports':ireports,'colon_edges':edges}

def eliminate(D,initial):
 """Only divide by explicit nonzero rational constants; preserve all branches."""
 base=dict(initial)
 def sub(f):
  for _ in range(30):
   ff=f.subs(base,simultaneous=True)
   if ff==f:return s.expand(ff)
   f=ff
  raise AssertionError('nonterminating substitution')
 while True:
  DD=D.applyfunc(sub);eqs=[s.factor(f) for f in dict.fromkeys(DD) if f!=0];found=False
  for f in eqs:
   for var in sorted(f.free_symbols,key=str):
    pol=s.Poly(f,var)
    if pol.degree()==1 and not pol.LC().free_symbols:
     base[var]=s.expand(-pol.TC()/pol.LC());found=True;break
   if found:break
  if not found:break
 base={k:sub(s.sympify(v)) for k,v in base.items()};vs=sorted(set().union(*(f.free_symbols for f in eqs)),key=str)
 return base,DD,eqs,vs

def main():
 x,g,U,Km,A,AP,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 u0,u1,u2,v0,al,be=s.symbols('u0 u1 u2 v0 al be');P=s.Matrix([[u0,0,0,0],[u1,u0*al,0,0],[u2,u0*be+u1*al,u0*al**2,0],[0,0,0,v0]]);PP=s.kronecker_product(P,P);S=lu*PP*U
 assert (PP*U-U*S).applyfunc(s.expand)==s.zeros(16,6)
 assert (S*A*S.T-u0**3*v0*(al**4*A-al**3*be*AP)).applyfunc(s.expand)==s.zeros(6)
 assert (S*AP*S.T-u0**3*v0*al**5*AP).applyfunc(s.expand)==s.zeros(6)
 assert s.factor(P.det())==u0**3*v0*al**3
 p,q,v=s.symbols('p q v');N=P.subs({u0:1,u1:p,u2:q,v0:1,al:1,be:0});NN=s.kronecker_product(N,N);S=lu*NN*U;K=lk*NN*Km;BB=(S*B*K.T).applyfunc(s.expand)
 assert (K*C*K.T-C).applyfunc(s.expand)==s.zeros(6) and (K*J*K.T-J).applyfunc(s.expand)==s.zeros(6)
 positions=[next((i,j) for i in range(6) for j in range(6) if B[i,j]==xx) for xx in x];images={xx:BB[i,j] for xx,(i,j) in zip(x,positions)}
 assert (B.subs(images,simultaneous=True)-BB).applyfunc(s.expand)==s.zeros(6)
 T=s.diag(1,al,al**2,v);TT=s.kronecker_product(T,T);SS=lu*TT*U;KK=lk*TT*Km;BS=(SS*B*KK.T/al**4/v).applyfunc(s.cancel)
 weights=[1/v,al/v,al**2/v,al/v,al**2/v,1,al**3/v,al,al**2,v/al**4,al**-2,al**-1,v/al**3,1,v/al**2,al**-1,1,v/al**2,al,v/al,v]
 for xx,(i,j),w in zip(x,positions,weights):assert s.cancel(BS[i,j]-w*xx)==0
 assert (KK*C*KK.T-al**4*v*C).applyfunc(s.expand)==s.zeros(6) and (KK*J*KK.T-al**3*v*J).applyfunc(s.expand)==s.zeros(6)
 assert D[0,0]==4*x[0]*x[10]
 # x0 != 0 and x10 != 0 are the two disjoint nonzero branches.
 assert s.diff(images[x[3]].subs({x[0]:1,x[10]:0}),p)==1
 assert s.diff(images[x[2]].subs({x[0]:1,x[10]:0}),q)==-1
 assert s.diff(images[x[15]].subs({x[0]:0,x[10]:1}),p)==1
 assert s.diff(images[x[13]].subs({x[0]:0,x[10]:1}),q)==-1
 empty=[]
 for initial in [{x[0]:1,x[10]:0,x[3]:0,x[2]:0},{x[0]:0,x[10]:1,x[15]:0,x[13]:0}]:
  base,DD,eqs,vs=eliminate(D,initial);G=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ);assert list(G)==[1];empty.append({'initial':{str(k):str(v) for k,v in initial.items()},'constant_pivot_elimination':{str(k):str(v) for k,v in base.items()},'residual_equations':list(map(str,eqs)),'Groebner_basis':['1']})
 low={x[0]:0,x[10]:0}
 # x9 != 0: normalize x9=1, then x12=x17=0 by p,q.
 assert s.diff(images[x[12]].subs({**low,x[9]:1}),p)==1
 assert s.diff(images[x[17]].subs({**low,x[9]:1}),q)==1
 base9,DD,eqs,vs=eliminate(D,{**low,x[9]:1,x[12]:0,x[17]:0});G=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ)
 # These consequences suffice for the exhaustive elementary case split in
 # the proof. Each is reduced against the original residual ideal.
 cons=[x[1],x[14],x[11]**2-x[15]**2-x[2],x[15]*(x[11]-x[15]),x[11]*x[13]+3*x[11]*x[16]-2*x[15]*x[16],x[11]*x[18]+x[16]**2+s.Rational(1,16),x[11]*x[18]+x[13]**2+2*x[13]*x[16]-x[15]*x[18]+s.Rational(1,16),x[15]**2*(x[15]*x[18]+s.Rational(1,8)),x[15]*x[16]*x[20]-x[19]/8,x[16]*x[20]+x[18]*x[19],x[11]*x[18]**2-x[15]*x[18]**2/2+x[18]/16]
 cons += [xx*x[2] for xx in [x[13],x[15],x[16],x[19],x[20]]]
 assert all(G.reduce(s.expand(f))[1]==0 for f in cons)
 h,mu,j=s.symbols('h mu j');zero={**dict.fromkeys(x,0),g:0};norm9={}
 norm9['a']={**zero,x[9]:1,x[11]:1,x[2]:1,x[4]:1,x[18]:-s.Rational(1,16)}
 for e in [-1,1]:norm9['b'+str(e)]={**zero,x[9]:1,x[11]:1,x[4]:1,x[15]:1,x[16]:s.Rational(e,4),x[13]:-s.Rational(e,4),x[18]:-s.Rational(1,8),x[20]:h,x[19]:2*e*h,x[8]:2*e*h,g:s.Rational(e,2)}
 for e in [-1,1]:
  for f in [-1,1]:norm9['c'+str(e)+str(f)]={**zero,x[9]:1,x[16]:e*s.I/4,x[13]:-e*s.I/4+f*s.I*s.sqrt(2)/4}
 exclusions=[]
 def exclude(name,values,field,degree,expected,parameter_ring):
  assert D.subs(values).applyfunc(s.cancel)==s.zeros(6),(name,D.subs(values));RR=R.subs(values).applyfunc(s.cancel);rels=[[(i//4,i%4,field.from_sympy(RR[i,k])) for i in range(16) if RR[i,k]] for k in range(6)];dims,steps=hilbert(rels,field,degree);assert dims==expected
  assert dims[-1]>s.binomial(degree+3,3)
  exclusions.append({'name':name,'coefficients':{str(k):str(v) for k,v in values.items()},'parameter_ring':parameter_ring,'generic_Hilbert_dimensions':dims,'steps':steps,'specialization_argument':'For the full degree-n word relation matrix, specialization can only lower rank; hence every permitted specialization has at least the generic quotient dimension.'})
 for name,vals in norm9.items():
  field=s.QQ.frac_field(h) if name.startswith('b') else s.QQ.algebraic_field(s.I,s.sqrt(2));dim=36 if name.startswith('c') else 37;exclude('x9_'+name,vals,field,4,[1,4,10,20,dim],'QQ[h]' if name.startswith('b') else 'QQ(i,sqrt(2))')
 # x9=0 forces x11=0, then x15=0 without dividing by parameters.
 low[x[9]]=0;DD=D.subs(low).applyfunc(s.expand)
 assert s.expand(DD[1,1]/4-x[1]*x[11])==0 and s.expand(DD[1,2]/2-x[1]*x[12]-x[11]**2)==0
 assert s.expand(x[11]*DD[1,2]/2-x[12]*DD[1,1]/4-x[11]**3)==0
 low[x[11]]=0;DD=D.subs(low).applyfunc(s.expand)
 assert s.expand(x[12]*DD[0,3]/2-x[15]*DD[1,2]/2-x[15]*DD[0,4]/2-x[15]**3)==0
 low[x[15]]=0
 # x12 != 0 forces x1=x3=0. Normalize x12=1 and kill x17,x19.
 assert s.expand(D[1,2].subs(low)-2*x[1]*x[12])==0 and s.expand(D[0,4].subs(low)+2*x[12]*x[3])==0
 init12={**low,x[12]:1,x[1]:0,x[3]:0};assert s.diff(images[x[17]].subs(init12),p)==1
 assert s.diff(images[x[19]].subs({**init12,x[17]:0,p:0}),q)==1
 base12,DD,eqs,vs=eliminate(D,{**init12,x[17]:0,x[19]:0});G12=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ)
 expected=s.groebner([x[16]**2-2*x[16]*x[5]+s.Rational(1,16),x[14]*x[5],x[20]],*vs,order='grevlex',domain=s.QQ);assert G12==expected
 variants12=[('main',{x[16]:h,x[5]:(h*h+s.Rational(1,16))/(2*h),x[14]:0,x[20]:0},4,[1,4,10,20,37],'QQ[h,h^-1]')]
 variants12 += [('boundary'+str(e),{x[16]:e*s.I/4,x[5]:0,x[14]:h,x[20]:0},5,[1,4,10,20,35,62],'QQ(i)[h]') for e in [-1,1]]
 for name,vals,degree,dims,ring in variants12:
  values={**{k:s.sympify(v).subs(vals) for k,v in base12.items()},**vals};exclude('x12_'+name,values,s.QQ_I.frac_field(h),degree,dims,ring)
 # x12=0: x17=0 would be an actual square relation c^2.
 low[x[12]]=0
 from verify_cy_three_commutators_reduction import tensor_quad,Y
 assert (R[:,2].subs(low)-tensor_quad(Y[2]**2)-2*x[17]*Km[:,5]).applyfunc(s.expand)==s.zeros(16,1)
 # x17 != 0: normalize to 1, kill x20 with q (p can remain free).
 init17={**low,x[17]:1};assert s.diff(images[x[20]].subs({**init17,p:0}),q)==2
 base17,DD,eqs,vs=eliminate(D,{**init17,x[20]:0})
 # Six residual equations; x1 != 0 gives a single regular orbit.
 r,ss,m,t,w,y,z=x[13],x[5],x[14],x[18],x[7],x[19],x[2]
 six=[x[1]*(-r+2*m*ss-ss),x[1]*(m-1),2*x[1]*m*t-x[1]*t-r*z,2*x[1]*m*y-x[1]*y-r*r+2*r*ss-m*z-s.Rational(1,16),m*(-r+2*ss),-r*y+m*t-2*m*w+y*ss+w]
 assert {s.Poly(f,*vs,domain=s.QQ).monic().as_expr() for f in eqs}=={s.Poly(f,*vs,domain=s.QQ).monic().as_expr() for f in six}
 # After x1=0, exactly these four equations remain; their elementary
 # split is m != 0 versus m=0. The exceptional m=-1 gauge is kept.
 four=[r*z,r*r-2*r*ss+m*z+s.Rational(1,16),m*(-r+2*ss),-r*y+m*t-2*m*w+y*ss+w]
 vs0=[v for v in vs if v!=x[1]];assert {s.Poly(f.subs(x[1],0),*vs0,domain=s.QQ).monic().as_expr() for f in eqs if f.subs(x[1],0)!=0}=={s.Poly(f,*vs0,domain=s.QQ).monic().as_expr() for f in four}
 assert s.expand(images[x[19]].subs(init17)-x[19]-p*(x[14]+1))==0
 variants17=[('mu',{x[1]:0,m:mu,ss:0,r:0,y:0,z:-1/(16*mu),w:h,t:(2-1/mu)*h},[1,4,10,20,39],'QQ[mu,mu^-1,h]; normalization here uses mu != -1'),('minus1',{x[1]:0,m:-1,ss:0,r:0,y:j,z:s.Rational(1,16),w:h,t:3*h},[1,4,10,20,39],'QQ[h,j]'),('zero',{x[1]:0,m:0,ss:(mu*mu+s.Rational(1,16))/(2*mu),r:mu,y:0,z:0,w:0,t:h},[1,4,10,20,42],'QQ[mu,mu^-1,h]')]
 for name,vals,dims,ring in variants17:
  values={**{k:s.sympify(v).subs(vals) for k,v in base17.items()},**vals};exclude('x17_'+name,values,s.QQ.frac_field(mu,h,j),4,dims,ring)
 vals={x[1]:1,m:1,ss:0,r:0,y:0,z:-s.Rational(1,16),w:0,t:0};normal={**{k:s.sympify(v).subs(vals) for k,v in base17.items()},**vals};RR=R.subs(normal);assert not RR.free_symbols and D.subs(normal)==s.zeros(6)
 regular=flag_regularity(RR);FF=RR*A*RR.T;assert cyclic(s.Matrix(list(FF)),1)==s.zeros(256,1) and RR.rank()==6
 # Any isomorphism preserves U and its marked Q. The invariant coordinates
 # x1 and x17 force al/v=1, v/al^2=1, hence al=v=1. The residual p,q
 # are forced to zero by x19 and x20. Common scalars are unrestricted.
 assert images[x[1]].subs(normal)==1 and images[x[17]].subs(normal)==1
 assert s.expand(images[x[19]].subs(normal)-2*p)==0
 assert s.expand(images[x[20]].subs(normal).subs(p,0)-2*q)==0
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Entire zero-commutator CY projection U=(ac-b^2,bc,c^2,ad,bd,cd); one regular isomorphism class; Aut_gr=Gm','mixed_dimension':21,'U':str(U),'A':str(A),'B':str(B),'C':str(C),'full_projection_stabilizer':str(P),'Q_covariance':'u0^3*v0*(al^4*Q-al^3*be*P4)','unipotent':str(N),'mixed_action':{str(k):str(v) for k,v in images.items()},'weights':list(map(str,weights)),'empty_nonzero_branches':empty,'x9_normalization':{str(k):str(v) for k,v in base9.items()},'x9_Groebner_basis':list(map(str,G)),'x9_coverage_consequences':list(map(str,cons)),'x12_normalization':{str(k):str(v) for k,v in base12.items()},'x12_Groebner_basis':list(map(str,G12)),'x17_normalization':{str(k):str(v) for k,v in base17.items()},'x17_six_equations':list(map(str,six)),'excluded_normal_families':exclusions,'regular_coefficients':{str(k):str(v) for k,v in normal.items()},'regular_relations':str(RR),'regularity':regular,'automorphisms':'lambda*I4, lambda != 0','limitations':['Other projection partitions 1111,211,22 remain open.','CI(2,3) and CI(2,4) strata and global classification remain open.','No independent audit or literature novelty claim.']}
 path=Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_curvilinear_three_one_complete_certificate.json';path.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: full21 coefficients and full marked stabilizer; all strata and specializations; unique Koszul/Frobenius regular class; full scalar automorphism group')

if __name__=='__main__':main()
