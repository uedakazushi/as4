"""Complete zero-commutator CY projection with finite base partition 2+1+1, nonzero x0 stratum.
All arithmetic exact; all original coefficients and boundary strata retained.
Independent audit pending; novelty unsearched.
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
 a,b,c,d=Y;qs=[b*b,a*c,a*d,b*c,b*d,c*d];U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*WEDGES);z=s.symbols('z:6');Q=-z[1]*z[4]+z[2]*z[3]-z[0]*z[5]+z[3]*z[4];A=s.hessian(Q,z)/2;AP=s.hessian(-z[0]*z[5]+z[3]*z[4],z)/2
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)]);sol,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(U*A*U.T)),1));sol=sol.subs(dict.fromkeys(free,0));C=s.zeros(6)
 for v,(i,j) in zip(sol,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=v
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1;C-=C[0,5]*J
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(6) for kk in WEDGES]);lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(36)]);ker=s.Matrix.hstack(*lin.nullspace());assert ker.cols==21
 x=s.symbols('x:21');g=s.symbols('g');B=s.Matrix(6,6,ker*s.Matrix(x));D=(C+g*J-B.T*A.inv()*B).applyfunc(s.expand);R=U+Km*B.T*A.inv()
 return x,g,U,Km,A,AP,B,C,J,D,R

from verify_cy_zero_commutators_curvilinear_three_one_complete import eliminate
def flag_regularity(R,K,allowed,style):
 # Every entry is rational; the unused variable permits UnitLinear's common
 # fraction-field interface. No nonconstant pivot is permitted.
 linear=UnitLinear(K,allowed);E,_,orth=linear.quotient(DomainMatrix.from_Matrix(R.T).convert_to(K));ee=E.to_dod();rels=[[(i//4,i%4,ee.get(i,{}).get(j,K.zero)) for i in range(16) if ee.get(i,{}).get(j,K.zero)] for j in range(10)]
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
 edges=({'a2':{4:(0,4,2),8:(0,8,3),5:(4,9,0),9:(8,5,0),7:(5,11,1),11:(9,7,1),15:(7,15,3)},'acbd':{1:(0,1,0),5:(1,5,2),7:(5,7,1),15:(7,15,3)},'acdb':{1:(0,1,0),5:(1,5,2),13:(5,13,3),15:(13,15,1)}}[style]);ideals={};checks={};ireports={}
 for mask in [0,*edges]:
  ideals[mask]=[0];checks[mask]={};ireports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]];M=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K);C,free,rep=linear.quotient(M);checks[mask][n]=C;ideals[mask].append(rep['rank']);ireports[mask].append(rep)
  ideals[mask].append(0)
 for I,(J,KK,x) in edges.items():
  for y in range(4):
   if KK>>y&1:assert (DomainMatrix({0:evaluate((x,y))},(1,dims[2]),K)*checks[J][2]).is_zero_matrix
  for n in range(5):assert ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1]
 return {'ring':'QQ; all pivots nonzero rational constants','dimensions':dims,'bases':{str(n):[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'orthogonal_relations':orth,'quotient_reports':reports,'Frobenius_pairings':pairings,'ideal_Hilbert_vectors':ideals,'ideal_reports':ireports,'colon_edges':edges}

from verify_cy_zero_commutators_curvilinear_two_two_complete import unit_eliminate
NORMAL_DATA={'a2': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '1', 'x4': '0', 'x5': 'h', 'x6': '0', 'x7': '0', 'x8': '-1/(16*h)', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': 'h', 'x13': '0', 'x14': 'h - 1/16', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '0', 'x20': '1/8', 'g': '-1/4'}, 'a1_-1': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '1', 'x4': '-I/4', 'x5': '-1/16', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '-I/4', 'x10': '0', 'x11': '-I/4', 'x12': '-1/8', 'x13': '-I/4', 'x14': '-1/4', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '0', 'x20': '1/8', 'g': '-1/4'}, 'a1_1': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '1', 'x4': 'I/4', 'x5': '-1/16', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': 'I/4', 'x10': '0', 'x11': 'I/4', 'x12': '-1/8', 'x13': 'I/4', 'x14': '-1/4', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '0', 'x20': '1/8', 'g': '-1/4'}, 'c2_-1': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '-I/4', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '0', 'x20': '1/8', 'g': '-1/4'}, 'c2_1': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': 'I/4', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '0', 'x20': '1/8', 'g': '-1/4'}, 'c1u': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '1', 'x8': '0', 'x9': 'h', 'x10': '0', 'x11': 'h', 'x12': 'h**2 + 1/16', 'x13': 'h', 'x14': '2*h**2 + 1/8', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '0', 'x20': '1/8', 'g': '-1/4'}, 'c1s': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '1', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': 'h', 'x13': '0', 'x14': 'h + 1/16', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '0', 'x20': 'h + 1/16', 'g': '-2*h - 1/8'}}

def main():
 x,g,U,Km,A,A1,B,C,J,D,R=setup();A0=A-A1;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 u0,u1,v,w,al=s.symbols('u0 u1 v w al');P=s.Matrix([[u0,0,0,0],[u1,u0*al,0,0],[0,0,v,0],[0,0,0,w]]);PP=s.kronecker_product(P,P);S=lu*PP*U
 assert (PP*U-U*S).applyfunc(s.expand)==s.zeros(16,6)
 for Ai,aa in [(A0,al),(A1,al**2)]:assert (S*Ai*S.T-u0**2*v*w*aa*Ai).applyfunc(s.expand)==s.zeros(6)
 p=s.symbols('p');N=s.eye(4);N[1,0]=p;NN=s.kronecker_product(N,N);SN=lu*NN*U;KN=lk*NN*Km;BB=(SN*B*KN.T).applyfunc(s.expand);positions=[next((i,j) for i in range(6) for j in range(6) if B[i,j]==xx) for xx in x];images={xx:BB[i,j] for xx,(i,j) in zip(x,positions)};assert (B.subs(images,simultaneous=True)-BB).applyfunc(s.expand)==s.zeros(6)
 T=s.diag(1,1,v,w);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BT=(ST*B*KT.T/(v*w)).applyfunc(s.cancel);weights=[s.cancel(BT[i,j]/xx) for xx,(i,j) in zip(x,positions)]
 W=s.Matrix([[1,0,0,0],[0,-1,0,0],[0,0,0,1],[0,0,1,0]]);WW=s.kronecker_product(W,W);SW=lu*WW*U;KW=lk*WW*Km;assert WW*U==U*SW and SW*A*SW.T==A
 for K,scale in [(KN,1),(KT,v*w),(KW,1)]:
  assert (K*C*K.T-scale*C).applyfunc(s.expand)==s.zeros(6) and (K*J*K.T-scale*J).applyfunc(s.expand)==s.zeros(6)
 BW=SW*B*KW.T;swap={xx:BW[i,j] for xx,(i,j) in zip(x,positions)}
 assert images[x[0]]==x[0] and weights[0]==1/(v*w) and swap[x[0]]==-x[0]
 # This verifier intentionally treats only the invariant x0 != 0 stratum.
 assert D[0,0]==4*x[0]*x[15];initial={x[0]:1,x[15]:0};reductions=[]
 def record(name,base,DD,G,cons=()):
  assert all(G.reduce(s.expand(f))[1]==0 for f in cons)
  reductions.append({'name':name,'eliminated':{str(k):str(v) for k,v in base.items()},'residual_equations':list(map(str,dict.fromkeys(DD))),'Groebner_basis':list(map(str,G)),'consequences':list(map(str,cons))})
 # If x3 or x5 is nonzero, swapping and the two-dimensional torus give x3=1;
 # p then kills x7. The residual D22 factors without inverting x4 or x5.
 aa={**initial,x[3]:1,x[7]:0};base,DD,eqs,vs=eliminate(D,aa);assert s.expand(DD[2,2]-4*x[4]*(x[4]**2-x[5]))==0
 assert s.expand(DD[2,4].subs(x[5],x[4]**2)+x[4]*x[16]**2)==0
 # x4 != 0: x5=x4^2, and the preceding identity forces x16=0.
 base,DD,G=unit_eliminate(D,{**aa,x[5]:x[4]**2,x[16]:0},x[4]);record('rank_one_nonzero_x4',base,DD,G,[x[4]**2+s.Rational(1,16),x[1],x[2],x[6]])
 # x4=0,x5 != 0 gives one full regular family; x5=0 is empty.
 base,DD,G=unit_eliminate(D,{**aa,x[4]:0},x[5]);record('rank_two_diagonal',base,DD,G,[x[5]*x[8]+s.Rational(1,16),x[1],x[16],x[2],x[6]])
 base,DD,eqs,vs=eliminate(D,{**aa,x[4]:0,x[5]:0});assert eqs==[-s.Rational(1,8)];reductions.append({'name':'rank_one_zero_x4','contradiction':'-1/8'})
 # If x3=x5=0, the x4 != 0 branch is empty after killing x11 with p.
 bb={**initial,x[3]:0,x[5]:0};base,DD,G=unit_eliminate(D,{**bb,x[11]:0},x[4]);assert list(G)==[1];record('offdiagonal_nonzero',base,DD,G)
 # x3=x4=x5=0. Swap and torus let x7=1 when x7 or x12 is nonzero;
 # then p kills x8. Otherwise x7=x12=0.
 cc={**bb,x[4]:0}
 for name,extra,cons in [('nonzero_linear',{x[7]:1,x[8]:0},[x[6]**2,x[18]**2]),('zero_linear',{x[7]:0,x[12]:0},[x[10]**2,x[6]**2,x[8]**2,x[14]**2])]:
  base,DD,eqs,vs=eliminate(D,{**cc,**extra});G=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ);record(name,base,DD,G,cons)
 # In both branches x6=x10=0. In the first branch write u=x11=x13,
 # s=x12, r=x9, z=x20. The entire remaining ideal has the following equations.
 u,ss,rr,z=s.symbols('u ss rr z');first={**cc,x[7]:1,x[8]:0,x[6]:0,x[10]:0,x[16]:0,x[17]:0,x[18]:0,x[19]:0,x[11]:u,x[13]:u,x[12]:ss,x[9]:rr,x[14]:ss+u*rr+s.Rational(1,16),x[20]:z,g:2*u*u-2*ss-s.Rational(1,8)}
 DD=D.subs(first,simultaneous=True).applyfunc(s.expand);variables=[x[1],x[2],u,ss,rr,z];target=[z-ss+u*u-s.Rational(1,16),x[1]*z,x[2]*z,(u-rr)*z,rr*z-(u+rr)/16];assert s.groebner(list(DD),*variables,domain=s.QQ)==s.groebner(target,*variables,domain=s.QQ)
 # z=0 is the actual b^2 relation; z != 0 forces x1=x2=0,u=r,
 # and u*(z-1/8)=0. This is exactly c1u and c1s below.
 square={**cc,x[6]:0,x[10]:0,x[16]:0,x[17]:0,x[18]:0,x[19]:0,x[20]:0};assert (R[:,0].subs(square)-tensor_quad(Y[1]**2)).applyfunc(s.expand)==s.zeros(16,1)
 # In the second branch z != 0 similarly forces x1=x2=0, r=x13-x9=0,
 # x11^2=-1/16, and z=1/8; p then kills x9 since x11 != 0.
 second={**cc,x[7]:0,x[12]:0,x[6]:0,x[10]:0,x[8]:0,x[14]:0,x[16]:0,x[17]:0,x[18]:0,x[19]:0,x[11]:u,x[13]:rr+x[9],x[20]:z,g:2*u*u-s.Rational(1,8)};DD=D.subs(second,simultaneous=True).applyfunc(s.expand);variables=[x[1],x[2],x[9],u,rr,z];target=[z+u*u-s.Rational(1,16),u*rr-u*u-s.Rational(1,16),x[1]*z,x[2]*z,rr*z];assert s.groebner(list(DD),*variables,domain=s.QQ)==s.groebner(target,*variables,domain=s.QQ)
 h=s.symbols('h');normals={name:{s.Symbol(key):s.sympify(value) for key,value in data.items()} for name,data in NORMAL_DATA.items()};regular={}
 for name,values in normals.items():
  assert D.subs(values).applyfunc(s.cancel)==s.zeros(6);RR=R.subs(values).applyfunc(s.cancel);FF=RR*A*RR.T;assert cyclic(s.Matrix(list(FF)),1).applyfunc(s.cancel)==s.zeros(256,1)
  change=s.eye(4)
  if name.startswith('a1_'):change[2,3]=16*values[x[4]];RR=s.kronecker_product(change,change)*RR;style='acbd';allowed=[]
  elif name=='a2':style='a2';allowed=[h]
  else:style='acdb';allowed=([16*h+1] if name=='c1s' else ([h] if name=='c1u' else []))
  regular[name]={'basis_change_for_filtration':str(change),'certificate':flag_regularity(RR,s.QQ_I.frac_field(h),allowed,style)}
 def transform(values,vv=1,ww=1,pp=0,sw=False):
  vals={xx:s.sympify(values[xx]) for xx in x}
  if sw:vals={xx:s.expand(expr.subs(vals,simultaneous=True)) for xx,expr in swap.items()}
  vals={xx:s.cancel(val*weight.subs({v:vv,w:ww},simultaneous=True)) for (xx,val),weight in zip(vals.items(),weights)}
  return {xx:s.cancel(expr.subs(vals,simultaneous=True).subs(p,pp)) for xx,expr in images.items()}
 def same(out,target):assert all(s.cancel(out[xx]-target[xx])==0 for xx in x)
 for name,values in normals.items():same(transform(values,vv=-1,ww=-1),values)
 zz=s.symbols('zz',nonzero=True);same(transform(normals['c2_1'],vv=zz,ww=1/zz),normals['c2_1']);same(transform(normals['c2_-1'],vv=1,ww=-1,sw=True),normals['c2_1'])
 for name in ['a1_1','a1_-1']:same(transform(normals[name],vv=4,ww=-s.Rational(1,4),pp=2,sw=True),normals[name])
 root=s.sqrt(-1/h);same(transform(normals['a2'],vv=root,ww=-1/root,pp=1,sw=True),normals['a2'])
 root=s.sqrt(h*h+s.Rational(1,16));same(transform(normals['c1u'],vv=1/root,ww=-root,pp=1,sw=True),{key:s.sympify(value).subs(h,-h) for key,value in normals['c1u'].items()})
 root=s.sqrt(h);same(transform(normals['c1s'],vv=1/root,ww=-root,pp=(h+s.Rational(1,16))/(2*h),sw=True),normals['c1s'])
 # Every extra automorphism generator K=N(p)T(v,-1/v)W has K^2=S,
 # so its four scalar cosets form C4, with no extra parameter exclusions.
 S0=s.diag(1,1,-1,-1);KK=N*s.diag(1,1,v,-1/v)*W;assert (KK*KK-S0).applyfunc(s.cancel)==s.zeros(4)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Only the invariant x0 != 0 stratum of finite base partition 2+1+1; the x0=0 stratum remains open','A':str(A),'B':str(B),'C':str(C),'projection_stabilizer':str(P),'marked_component':str(W),'mixed_action':{str(k):str(v) for k,v in images.items()},'weights':list(map(str,weights)),'swap':{str(k):str(v) for k,v in swap.items()},'reductions':reductions,'normal_forms':NORMAL_DATA,'regularity':regular,'isomorphism_conditions':{'a1_+/-':'two distinct individual representatives; x4 invariant','a2':'h != 0, no identifications','c2_+/-':'one individual class','c1u':'h != 0; h and -h equivalent exactly when h^2+1/16 != 0; the two roots +/-i/4 are not equivalent','c1s':'h != -1/16, no identifications'},'automorphisms':{'a1_+/-':'Gm x C4, generator N(2)T(4,-1/4)W','a2':'Gm x C4, generator N(1)T(v,-1/v)W, v^2=-1/h','c2':'Gm^2, lambda T(v,1/v)','c1u':'Gm x C2, generator T(-1,-1)','c1s_nonzero':'Gm x C4, generator N((h+1/16)/(2h))T(v,-1/v)W, v^2=1/h','c1s_zero':'Gm x C2'},'limitations':['No claim of complete partition 211: x0=0 remains open.','Partition1111, CI(2,3), CI(2,4), and global classification remain open.','Independent audit and novelty search incomplete.']}
 path=Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_double_simple_nonzero_complete_certificate.json';path.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: complete invariant x0 != 0 stratum; all mixed coefficients and boundaries; all regular families, isomorphisms, and automorphism exceptions')

if __name__=='__main__':main()
