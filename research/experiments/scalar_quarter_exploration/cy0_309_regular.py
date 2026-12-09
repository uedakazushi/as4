import json,sympy as s,sys
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad,Y
p=json.load(open('work/309_l_bc_constant.json'));a,b,c,d=Y;k=s.symbols('k',nonzero=True);h=s.symbols('h');u=s.symbols('u:7')
R=s.zeros(16,6)
rels=[{(1,2):1,(2,1):1},{(0,0):1,(1,2):s.I*k},{(0,1):1,(0,2):1,(1,0):-s.I,(2,0):-s.I},{(3,0):1,(0,3):-1},{(3,1):1,(2,3):s.I,(2,0):-s.I*h},{(3,2):1,(1,3):s.I,(0,2):-h}]
for j,rr in enumerate(rels):
 for (x,y),co in rr.items():R[4*x+y,j]=co
piv=[6,0,1,12,13,14];assert R[piv,:].det()==1
for name,ix,sub,h0 in [('zero0',0,dict.fromkeys(u,0)|{u[1]:1,u[4]:-k,u[5]:k},0),('p0',4,dict.fromkeys(u,0)|{u[0]:-1,u[2]:1,u[4]:k,u[6]:-k},1)]:
 rec=p[ix];Zs=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']]);Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);C=s.Matrix(rec['C']).subs(sub,simultaneous=True);D=s.diag(*([1]*5+[s.I]*6));F=(Z*D*C*D).applyfunc(s.expand);R0=R.subs(h,h0);assert(F-R0*R0[piv,:].inv()*F[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
 assert all(s.expand(s.sympify(q).subs(sub,simultaneous=True))==0 for q in rec['pfaffians']);print('SOURCE_ALL_K_PASS',name,flush=True)
 CM=C.subs(k,1);rows=list(Zs.T.rref()[1]);kr=[4*x+y for x,y in combinations(range(4),2)]
 def act(G):
  G2=s.kronecker_product(G,G);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[kr,:];assert(G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);return s.diag(PS,PK)
 B,Dd=s.symbols('B Dd',nonzero=True)
 G=s.diag(B,B,B,Dd)if h0==0 else B*s.eye(4);T=act(G);factor=B**3*Dd if h0==0 else B**4;assert(T*CM*T.T-factor*CM).applyfunc(s.expand)==s.zeros(11)
 G=s.zeros(4);G[0,0]=s.I;G[1,2]=G[2,1]=1;G[3,3]=1 if h0==0 else -s.I
 if h0:G[0,3]=s.I
 T=act(G);CN=(T*CM*T.T).applyfunc(s.expand);loc=next((x,y)for x,y in combinations(range(11),2)if CM[x,y]!=0);fac=s.cancel(CN[loc]/CM[loc]);assert(CN-fac*CM).applyfunc(s.expand)==s.zeros(11);assert G**4==s.eye(4);print('FULL_AUT_GENERATORS_PASS',name,'TOP_FACTOR',fac,flush=True)
# Free-polynomial arithmetic for the Ore derivation identities, without assuming a PBW basis.
def add(*ps):
 out={}
 for p0 in ps:
  for word,co in p0.items():out[word]=s.expand(out.get(word,0)+co)
 return {word:co for word,co in out.items()if co!=0}
def scale(p0,co):return {w:s.expand(c0*co)for w,c0 in p0.items()if s.expand(c0*co)!=0}
def mul(p0,q0):
 out={}
 for w,co in p0.items():
  for v,cc in q0.items():out[w+v]=s.expand(out.get(w+v,0)+co*cc)
 return {w:co for w,co in out.items()if co!=0}
base=rels[:3];sig=[{(0,):1},{(2,):-s.I},{(1,):-s.I}];delta=[{}, {(2,0):s.I*h},{(0,2):h}]
def sigma(p0):return add(*[scale(mul(sig[w[0]],sig[w[1]]),co)for w,co in p0.items()])
def der(p0):return add(*[scale(add(mul(sig[w[0]],delta[w[1]]),mul(delta[w[0]],{(w[1],):1})),co)for w,co in p0.items()])
assert sigma(base[0])==scale(base[0],-1);assert sigma(base[1])==add(base[1],scale(base[0],-s.I*k));assert sigma(base[2])==scale(base[2],-s.I)
aa={(0,):1};cc={(2,):1}
assert add(der(base[0]),scale(add(mul(base[1],aa),scale(mul(aa,base[1]),-1)),-h/(s.I*k)),scale(mul(aa,base[0]),-h))=={}
assert der(base[1])=={}
assert add(der(base[2]),scale(add(mul(base[1],cc),mul(cc,base[1]),scale(mul(base[0],cc),-s.I*k)),-h))=={}
print('ALL_ORE_AUTOMORPHISM_DERIVATION_IDENTITIES_PASS',flush=True)
# Zhang twist in basis(a,x=b+c,y=b-c), and its commutative quadratic-CI dual.
B0=s.zeros(9,3);B0[4,0]=1;B0[8,0]=-1;B0[1,1]=1;B0[3,1]=-s.I;B0[7,2]=1;B0[5,2]=-1;B0[0,2]=-4*s.I/k
rho=s.diag(-s.I,1,-1);Tw=s.kronecker_product(s.eye(3),rho.inv())*B0;assert all(s.Matrix(3,3,Tw[:,j])==s.Matrix(3,3,Tw[:,j]).T for j in range(3))
E=s.zeros(9,3);E[2,0]=E[6,0]=s.Rational(1,2);E[4,1]=1;E[8,1]=-1;E[0,2]=1;E[5,2]=E[7,2]=-2/k;assert Tw.T*E==s.zeros(3);assert E.rank()==3
print('CLIFFORD_TWIST_AND_QUADRATIC_DUAL_PASS',flush=True)
