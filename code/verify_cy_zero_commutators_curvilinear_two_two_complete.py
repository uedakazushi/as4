"""Complete zero-commutator CY projection with finite base partition 2+2.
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
 a,b,c,d=Y;qs=[b*b,d*d,a*c,a*d,b*c,b*d];U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*WEDGES);z=s.symbols('z:6');Q=-z[2]*z[5]+z[3]*z[4]-z[0]*z[1]+z[5]**2;A=s.hessian(Q,z)/2;AP=s.hessian(-z[0]*z[1]+z[5]**2,z)/2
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
 edges=({4:(0,4,2),6:(4,6,1),7:(6,7,0),15:(7,15,3)} if style=='cbad' else {1:(0,1,0),3:(1,3,1),7:(3,7,2),15:(7,15,3)});ideals={};checks={};ireports={}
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

NORMAL_DATA={'I-1': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '1/8', 'x6': '-I/4', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': 'I/4', 'x17': '0', 'x18': '0', 'x19': '-I/2', 'x20': '0', 'g': '-1/4'}, 'II-1': {'x0': '0', 'x1': '0', 'x2': '1/(16*h)', 'x3': '0', 'x4': 'h', 'x5': '0', 'x6': '-I/8', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '-1/16', 'x11': '1', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '-4*I*h - I/(64*h)', 'x20': '0', 'g': '-1/8'}, 'III-1': {'x0': '0', 'x1': '0', 'x2': '1', 'x3': '0', 'x4': '1/8', 'x5': '0', 'x6': '-1/4', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '1/4', 'x17': '0', 'x18': '0', 'x19': '-1/2', 'x20': '0', 'g': '0'}, 'I1': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '1/8', 'x6': 'I/4', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '-I/4', 'x17': '0', 'x18': '0', 'x19': 'I/2', 'x20': '0', 'g': '-1/4'}, 'II1': {'x0': '0', 'x1': '0', 'x2': '1/(16*h)', 'x3': '0', 'x4': 'h', 'x5': '0', 'x6': 'I/8', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '-1/16', 'x11': '1', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': '0', 'x19': '4*I*h + I/(64*h)', 'x20': '0', 'g': '-1/8'}, 'III1': {'x0': '0', 'x1': '0', 'x2': '1', 'x3': '0', 'x4': '1/8', 'x5': '0', 'x6': '1/4', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '-1/4', 'x17': '0', 'x18': '0', 'x19': '1/2', 'x20': '0', 'g': '0'}, 'a1': {'x6': '0', 'x7': '1', 'x8': '0', 'x16': '0', 'x0': '1', 'x17': '-1', 'x10': '0', 'x15': '0', 'x20': '0', 'x4': '0', 'g': '-1/4', 'x12': '0', 'x13': '0', 'x14': '1/16', 'x9': '-1', 'x18': '1/16', 'x19': '0', 'x1': '0', 'x11': '0', 'x2': '0', 'x3': '0', 'x5': '1/8'}, 'a0': {'x6': '0', 'x7': '1', 'x8': '0', 'x16': '0', 'x0': '1', 'x17': '1', 'x10': '0', 'x15': '-2', 'x20': '0', 'x4': '0', 'g': '0', 'x12': '0', 'x13': '0', 'x14': '-1/16', 'x9': '1', 'x18': '-1/16', 'x19': '-2*h', 'x1': '0', 'x11': '0', 'x2': 'h', 'x3': '2', 'x5': '0'}, 'c1': {'x6': '0', 'x7': '1', 'x8': '0', 'x16': '0', 'x0': '0', 'x5': '0', 'g': '0', 'x12': '0', 'x13': '0', 'x17': '-3', 'x19': '-h/2', 'x20': '0', 'x1': '0', 'x10': '0', 'x11': '0', 'x18': '-1/16', 'x14': '-1/16', 'x9': '1', 'x2': '0', 'x15': '1', 'x3': '4', 'x4': 'h'}, 'cminus': {'x6': '0', 'x7': '1', 'x8': '0', 'x16': '0', 'x0': '0', 'x5': '0', 'g': '0', 'x12': '0', 'x13': '0', 'x17': '-1', 'x19': '-h', 'x20': '0', 'x1': '0', 'x10': '0', 'x11': '0', 'x18': '-1/16', 'x14': '-1/16', 'x9': '-1', 'x2': '1', 'x15': '0', 'x3': 'h', 'x4': '1/8'}, 'r_nonzero': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '1/16 - h**2', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': 'h', 'x17': '0', 'x18': '0', 'x19': '(1/16 - h**2)/h', 'x20': '0', 'g': '2*h**2 - 1/8'}, 'r_zero': {'x0': '1', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '1/16', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '1', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '-1/16', 'x15': '0', 'x16': '0', 'x17': '1', 'x18': '-1/16', 'x19': '0', 'x20': '0', 'g': '-1/8'}, 'disc_nonzero': {'x0': '0', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '1', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '-1/16', 'x15': '0', 'x16': '0', 'x17': 't + 1', 'x18': '-1/16 - 1/(4*t)', 'x19': '0', 'x20': '0', 'g': '-1/8'}, 'disc_exception': {'x0': '0', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '1', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '-1/16', 'x15': '0', 'x16': '0', 'x17': '-1', 'x18': '1/16', 'x19': 'h', 'x20': '0', 'g': '-1/8'}, 'disc_zero-1': {'x0': '0', 'x1': '0', 'x2': '1', 'x3': '0', 'x4': 'h', 'x5': '0', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '-1/4', 'x17': '0', 'x18': '0', 'x19': '4*h', 'x20': '0', 'g': '0'}, 'disc_zero1': {'x0': '0', 'x1': '0', 'x2': '1', 'x3': '0', 'x4': 'h', 'x5': '0', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '0', 'x12': '0', 'x13': '0', 'x14': '0', 'x15': '0', 'x16': '1/4', 'x17': '0', 'x18': '0', 'x19': '-4*h', 'x20': '0', 'g': '0'}}

def unit_eliminate(D,initial,k):
 """Only rational constants times powers of the assumed nonzero k are inverted."""
 base=dict(initial)
 def sub(f):
  for _ in range(30):
   ff=f.subs(base,simultaneous=True)
   if ff==f:return s.cancel(ff)
   f=ff
  raise AssertionError('substitution cycle')
 while True:
  DD=D.applyfunc(sub);eqs=[s.factor(f) for f in dict.fromkeys(DD) if f!=0];found=False
  for f in eqs:
   for var in sorted(f.free_symbols-{k},key=str):
    pol=s.Poly(f,var)
    if pol.degree()!=1:continue
    lc=s.factor(pol.LC());n,den=lc.as_numer_denom()
    if lc.free_symbols<={k} and len(s.Poly(n,k).terms())==len(s.Poly(den,k).terms())==1:
     base[var]=s.cancel(-pol.TC()/lc);found=True;break
   if found:break
  if not found:break
 base={v:sub(s.sympify(val)) for v,val in base.items()};vs=sorted(set().union(*(f.free_symbols for f in eqs)),key=str);iv=s.symbols('inverse_unit');polys=[s.together(f).as_numer_denom()[0] for f in eqs]+[iv*k-1];G=s.groebner(polys,iv,*vs,order='grevlex',domain=s.QQ)
 return base,DD,G

def main():
 x,g,U,Km,A,A1,B,C,J,D,R=setup();A0=A-A1;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 u0,u1,v0,v1,al,be=s.symbols('u0 u1 v0 v1 al be');P=s.Matrix([[u0,0,0,0],[u1,u0*al,0,0],[0,0,v0,0],[0,0,v1,v0*be]]);PP=s.kronecker_product(P,P);S=lu*PP*U
 assert (PP*U-U*S).applyfunc(s.expand)==s.zeros(16,6)
 for Ai,w in [(A0,al*be),(A1,al**2*be**2)]:assert (S*Ai*S.T-u0**2*v0**2*w*Ai).applyfunc(s.expand)==s.zeros(6)
 p,q,v=s.symbols('p q v');N=P.subs({u0:1,v0:1,u1:p,v1:q,al:1,be:1});NN=s.kronecker_product(N,N);S=lu*NN*U;K=lk*NN*Km;BB=(S*B*K.T).applyfunc(s.expand)
 assert (K*C*K.T-C).applyfunc(s.expand)==s.zeros(6) and (K*J*K.T-J).applyfunc(s.expand)==s.zeros(6)
 positions=[next((i,j) for i in range(6) for j in range(6) if B[i,j]==xx) for xx in x];images={xx:BB[i,j] for xx,(i,j) in zip(x,positions)};assert (B.subs(images,simultaneous=True)-BB).applyfunc(s.expand)==s.zeros(6)
 T=s.diag(1,al,v,v/al);TT=s.kronecker_product(T,T);SS=lu*TT*U;KK=lk*TT*Km;BS=(SS*B*KK.T/v**2).applyfunc(s.cancel);weights=[s.cancel(BS[i,j]/xx) for xx,(i,j) in zip(x,positions)]
 assert (KK*C*KK.T-v**2*C).applyfunc(s.expand)==s.zeros(6) and (KK*J*KK.T-v**2*J).applyfunc(s.expand)==s.zeros(6)
 W=s.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]);WW=s.kronecker_product(W,W);SW=lu*WW*U;KW=lk*WW*Km;assert WW*U==U*SW and SW*A*SW.T==A and KW*C*KW.T==C and KW*J*KW.T==J
 BW=SW*B*KW.T;swap={xx:BW[i,j] for xx,(i,j) in zip(x,positions)}
 reductions=[]
 def record(name,base,DD,G,consequences=()):
  assert all(G.reduce(s.expand(f))[1]==0 for f in consequences)
  reductions.append({'name':name,'eliminated':{str(k):str(v) for k,v in base.items()},'residual_equations':list(map(str,dict.fromkeys(DD))),'Groebner_basis':list(map(str,G)),'checked_consequences':list(map(str,consequences))})
 k=x[6];assert images[x[7]]==q*k+x[7] and images[x[12]]==p*k+x[12]
 # k != 0: use p,q to kill x7,x12. Swap covers x5 != 0.
 base,DD,G=unit_eliminate(D,{x[0]:1,x[17]:x[9],x[7]:0,x[12]:0},k)
 record('k_nonzero_x0_nonzero',base,DD,G,[k*k+s.Rational(1,16),x[1],x[11],x[13],x[14],x[15],x[2]])
 low={x[0]:0,x[5]:0,x[7]:0,x[12]:0}
 for delta in [0,1]:
  base,DD,G=unit_eliminate(D,{**low,x[11]:1,x[17]:x[9]+delta},k)
  if delta:assert list(G)==[1];cons=[]
  else:cons=[k*k+s.Rational(1,64),x[20]**2,x[2]*x[4]-s.Rational(1,16)]
  record('k_nonzero_x11_nonzero_delta'+str(delta),base,DD,G,cons)
 base,DD,G=unit_eliminate(D,{**low,x[10]:0,x[11]:0},k);record('k_nonzero_x10_x11_zero',base,DD,G,[k*k-s.Rational(1,16),x[1],x[3],x[2]*x[4]-s.Rational(1,8)])
 # k=0, (x7,x12) != (0,0): swap then torus gives x7=1; q,p kill x8,x16.
 assert s.diff(images[x[8]].subs({k:0,x[7]:1}),q)==2
 assert s.diff(images[x[16]].subs({k:0,x[7]:1}),p)==1
 init={k:0,x[7]:1,x[8]:0,x[16]:0};three={}
 for name,extra in [('a',{x[0]:1,x[17]:x[9]}),('b',{x[0]:0,x[5]:1,x[18]:x[14]}),('c',{x[0]:0,x[5]:0})]:
  base,DD,eqs,vs=eliminate(D,{**init,**extra});G=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ);three[name]=(base,G)
  cons=([x[1]**2,x[11]**2,x[5]**2*(x[5]-s.Rational(1,8)),x[3]*x[5]**2,x[3]**2+512*x[5]**2-32*x[5]-4,x[2]*x[5]-x[11]/8] if name=='a' else ([x[1],x[10],x[11],x[2],x[20],x[9]-1] if name=='b' else [x[1]**2,x[10]**2,x[11],(x[18]+s.Rational(1,16))**2,x[14]+x[18]+s.Rational(1,8),x[9]**2-1,x[2]*(x[9]+1),x[15]*(x[9]-1),x[15]**2*x[3]-4*x[15],-x[18]+x[2]*x[4]+x[9]/16-s.Rational(1,8)]))
  record('k_zero_x7_nonzero_'+name,base,DD,G,cons)
 bvals={**{key:s.sympify(value).subs({x[1]:0,x[10]:0,x[11]:0,x[2]:0,x[20]:0,x[9]:1}) for key,value in three['b'][0].items()},x[1]:0,x[10]:0,x[11]:0,x[2]:0,x[20]:0,x[9]:1}
 assert (R[:,1].subs(bvals)-tensor_quad(Y[3]**2)).applyfunc(s.expand)==s.zeros(16,1)
 # k=x7=x12=0. If x11 != 0, x10=0 follows from D11; swap covers the other case.
 small={x[i]:0 for i in [6,7,12,10]};base,DD,eqs,vs=eliminate(D,{**small,x[11]:1});assert eqs==[s.Rational(1,8)]
 reductions.append({'name':'x11_nonzero_final','constant_contradiction':'1/8','eliminated':{str(k):str(v) for k,v in base.items()}})
 small[x[11]]=0
 # x0 != 0, normalized to 1; all remaining boundary equations checked before gauging.
 base,DD,eqs,vs=eliminate(D,{**small,x[0]:1,x[17]:x[9]});G=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ)
 record('final_x0_nonzero',base,DD,G,[x[8],x[13],x[15]**2,(x[14]-x[18])**2,x[1]*(x[16]**2-s.Rational(1,16)),x[2]*(x[16]**2-s.Rational(1,16))])
 # At x16^2=1/16 the actual b^2 relation excludes the whole boundary.
 square={**small,x[0]:1,x[3]:0,x[20]:0,x[4]:0,x[5]:0,x[15]:0,x[17]:x[9]};assert (R[:,0].subs(square)-tensor_quad(Y[1]**2)).applyfunc(s.expand)==s.zeros(16,1)
 # If x0=x5=0, put delta=x17-x9, epsilon=x14-x18.
 delta,rr=s.symbols('delta rr');cc=s.Rational(1,4)-4*rr**2
 pre={**small,x[0]:0,x[5]:0,x[16]:rr,x[17]:x[9]+delta,x[18]:x[14]-cc/delta,x[1]:0,x[15]:0,x[2]:0,x[3]:0,x[20]:0,x[4]:0};DD=D.subs(pre,simultaneous=True).applyfunc(s.cancel)
 assert s.cancel(rr*DD[2,4]-x[14]*DD[2,2]/2-2*rr**2*delta)==0
 # When cc != 0, delta != 0, so this identity forces rr=0; D44 then
 # makes x9*x14=-1/16, and D24,D34 force x8=x13=0.
 # cc=0: choose delta=0 by swapping, then rr=+/-1/4. The normalization
 # x9=x14=0 is possible since the p,q action has determinant -4*rr^2.
 for e in [-1,1]:
  r0=s.Rational(e,4);base,DD,eqs,vs=eliminate(D,{**small,x[0]:0,x[5]:0,x[16]:r0,x[17]:x[9],x[9]:0,x[14]:0});G=s.groebner(eqs,*vs,order='grevlex',domain=s.QQ)
  record('final_delta_zero_'+str(e),base,DD,G,[x[20]**2,x[1]*x[3],x[2]*x[3]])
 # All actual representatives, including every excluded family.
 h,t=s.symbols('h t');normals={name:{s.Symbol(key):s.sympify(value) for key,value in data.items()} for name,data in NORMAL_DATA.items()};results={}
 regular={'I1':('cbad',[]),'I-1':('cbad',[]),'a1':('cbad',[]),'r_nonzero':('cbad',[h,4*h-1,4*h+1]),'r_zero':('cbad',[]),'disc_nonzero':('abcd',[t]),'disc_exception':('abcd',[])}
 bad={'II1':(4,38),'II-1':(4,38),'III1':(4,40),'III-1':(4,40),'a0':(4,39),'c1':(4,42),'cminus':(3,21),'disc_zero1':(3,24),'disc_zero-1':(3,24)}
 for name,values in normals.items():
  assert D.subs(values).applyfunc(s.cancel)==s.zeros(6),(name,D.subs(values));RR=R.subs(values).applyfunc(s.cancel);field=s.QQ_I.frac_field(h,t)
  if name in regular:
   style,allowed=regular[name];reg=flag_regularity(RR,field,allowed,style);FF=RR*A*RR.T;assert cyclic(s.Matrix(list(FF)),1).applyfunc(s.cancel)==s.zeros(256,1);results[name]={'regularity':reg}
  else:
   degree,dim=bad[name];rels=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,steps=hilbert(rels,field,degree);assert dims[-1]==dim>s.binomial(degree+3,3);results[name]={'generic_dimensions':dims,'steps':steps,'all_specializations':'Full word relation matrix rank cannot increase under specialization.'}
 # Exact transformations on all coefficients. Their necessity is obtained
 # from the full stabilizer and invariant coordinates in the proof.
 def transform(values,aa=1,vv=1,pp=0,qq=0,sw=False):
  vals={xx:s.sympify(values[xx]) for xx in x}
  if sw:vals={xx:s.expand(expr.subs(vals,simultaneous=True)) for xx,expr in swap.items()}
  vals={xx:s.cancel(val*wt.subs({al:aa,v:vv},simultaneous=True)) for (xx,val),wt in zip(vals.items(),weights)}
  return {xx:s.cancel(expr.subs(vals,simultaneous=True).subs({p:pp,q:qq},simultaneous=True)) for xx,expr in images.items()}
 def same(out,target):assert all(s.cancel(out[xx]-target[xx])==0 for xx in x)
 z=s.symbols('z',nonzero=True)
 same(transform(normals['I-1'],vv=s.sqrt(2)/4,sw=True),normals['I1'])
 for name in ['I1','r_nonzero']:same(transform(normals[name],aa=z*z,vv=z**3),normals[name])
 same(transform(normals['a1'],vv=-1),normals['a1'])
 same(transform(normals['r_nonzero'],vv=s.sqrt(s.Rational(1,16)-h*h),sw=True),{key:s.sympify(value).subs(h,-h) for key,value in normals['r_nonzero'].items()})
 limitD=transform(normals['r_nonzero'],pp=-1/(32*h),qq=1/(2*h));same({xx:s.limit(value,h,0) for xx,value in limitD.items()},normals['r_zero'])
 same(transform(normals['r_zero'],vv=-1,pp=q/16,qq=q),normals['r_zero'])
 same(transform(normals['r_zero'],aa=s.Rational(1,16),vv=s.Rational(1,256),sw=True),normals['r_zero'])
 same(transform(normals['disc_nonzero'],vv=z,pp=q/(8*t),qq=q),normals['disc_nonzero'])
 same(transform(normals['disc_nonzero'],aa=s.Rational(1,16),vv=s.Rational(1,256),sw=True),{key:s.sympify(value).subs(t,4/t) for key,value in normals['disc_nonzero'].items()})
 same(transform(normals['disc_exception'],vv=z,pp=p,qq=q),normals['disc_exception'])
 same(transform(normals['disc_exception'],aa=s.Rational(1,16),vv=s.Rational(1,256),sw=True),{key:s.sympify(value).subs(h,-h) for key,value in normals['disc_exception'].items()})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Entire zero-commutator CY projection U=(b^2,d^2,ac,ad,bc,bd): three individual representatives and three one-parameter families, full isomorphisms and automorphisms','A':str(A),'B':str(B),'C':str(C),'full_connected_stabilizer':str(P),'component_swap':str(W),'mixed_action':{str(k):str(v) for k,v in images.items()},'torus_weights':list(map(str,weights)),'swap_action':{str(k):str(v) for k,v in swap.items()},'reductions':reductions,'normal_forms':NORMAL_DATA,'regularity_and_exclusions':results,'isomorphisms':{'A':'I1 and I-1 are isomorphic','B':'a1 individual representative','D':'r_zero individual representative; a degeneration of C_r','C_r':'r != 0, +/-1/4; r equivalent to -r only','E_t':'t != 0,-2; t equivalent to 4/t only','F_h':'h arbitrary; h equivalent to -h only'},'limitations':['Finite base partitions 1111 and 211, CI(2,3), CI(2,4), and other global strata remain open.','Independent audit and novelty search incomplete.']}
 path=Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_curvilinear_two_two_complete_certificate.json';path.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all21 mixed coefficients; all projection stabilizers and boundary strata; three individual regular representatives and three complete regular families; exact isomorphism transformations')

if __name__=='__main__':main()
