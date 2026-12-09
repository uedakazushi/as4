import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_flag_edge_eps1');base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');local={str(x):x for x in(*sv,h)};reports=[]
def fmt(pp):
 if hasattr(pp,'ring'):return str(pp).replace('**','^')
 terms=[]
 for mon,co in s.Poly(pp,*sv,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,unit,targets=()):
 subs={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pp):
  for j,co in subs.items():pp=pp.compose(v[j],co)
  return pp
 eq={}
 for pp in D['generators']:
  q=sub(pp)
  if q:q=q.monic();eq[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);actual=[]
 for pp in targets:
  pp=s.sympify(pp)
  for j,co in su.items():pp=pp.subs(sv[j],co)
  pp=s.expand(pp)
  if pp!=0:actual.append(pp)
 variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;ideal J='+','.join(fmt(pp)for pp in eq.values())+',h*('+fmt(pf)+')-1;ideal G=slimgb(J);'
 if unit:script+='if(reduce(poly(1),G)!=0){ERROR("Unit");}'
 else:script+='if(reduce(poly(1),G)!=1){ERROR("Proper");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal REDT=reduce(T,G);for(int j=1;j<=ncols(REDT);j++){if(REDT[j]!=0){ERROR("Necessary");}}'
 script+='ideal RED=reduce(J,G);for(int k=1;k<=ncols(RED);k++){if(RED[k]!=0){ERROR("Original");}}print("SIMPLE_EDGE1_EXACT_PASS");quit;';report=replay(script,name,subdir='finite_three_simple_edge1_elimination',marker='SIMPLE_EDGE1_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'unit':unit,'necessary_targets':list(map(str,actual))});reports.append(report)
r,m,n,p=sv[0],sv[11],sv[13],sv[12];x=m+2*n
core=[sv[j]for j in(2,3,4,5,14)]+[2*sv[10]-m+2*n,sv[9]-2*n,2*sv[7]+x,sv[6]-2*r*n,r*x*x-4*sv[6]*m-x*x-4*sv[6]*p]
chart('v0one_v1zero',{0:1,1:0,5:0},True)
chart('v1one_core',{1:1,8:0},False,core)
chart('bothzero_v2one_v6zero',{0:0,1:0,2:1,6:0},True)
chart('bothzero_v2one_v11zero',{0:0,1:0,2:1,4:s.Rational(1,2),6:1,11:0},True)
chart('bothzero_v2one_v7zero',{0:0,1:0,2:1,4:s.Rational(1,2),6:1,8:sv[5]-1,7:0},True)
chart('bothzero_v2one_last',{0:0,1:0,2:1,4:s.Rational(1,2),6:1,5:0,8:-1,10:0},True)
chart('bothzero_v2zero',{0:0,1:0,2:0,4:1,6:0,11:1+sv[5]*sv[9]},True)
print('ALL_PRIMITIVE_REPLAYS_PASS',flush=True)
from functools import lru_cache
from itertools import product
from apolar_multivariate_filtration import certify_apolar_multivariate_filtration
Z=D['frame'];C=D['matrix'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda j,k:ZI[j,rows.index(k)]if k in rows else 0)
@lru_cache(None)
def pf(ids):
 if not ids:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ids[0],ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))))
Q=s.Matrix(6,6,lambda j,k:0 if j==k else(-1)**(j+k)*pf(tuple(t for t in range(6)if t not in(j,k)))if j<k else-(-1)**(j+k)*pf(tuple(t for t in range(6)if t not in(j,k))))
P=pf(tuple(range(6)));assert(C[:6,:6]*Q-P*s.eye(6)).applyfunc(s.expand)==s.zeros(6)
square=C[6:,:6]*Q[:,5]
r,m,n,p=s.symbols('r m n p');x=m+2*n;linear={sv[1]:1,sv[8]:0,sv[2]:0,sv[3]:0,sv[4]:0,sv[5]:0,sv[14]:0,sv[0]:r,sv[6]:2*r*n,sv[9]:2*n,sv[7]:-x/2,sv[10]:m/2-n,sv[11]:m,sv[12]:p,sv[13]:n}
assert(square.subs(linear)-s.Matrix([-r*x,0,0,0,0,0])).applyfunc(s.expand)==s.zeros(6,1)
assert s.expand(P.subs(linear)-x*(m*r+m-2*n*r+2*n)/2)==0
zero={sv[0]:0,sv[1]:0,sv[2]:0};T=sv[11]*sv[4]-sv[5]*sv[9]+sv[6]*sv[8]
assert(square.subs(zero)-s.Matrix([0,0,0,0,0,sv[4]*T])).applyfunc(s.expand)==s.zeros(6,1)
assert s.expand(P.subs(zero)-sv[3]*T)==0
# Full additive action, including every boundary gauge used in the cover.
t=s.Symbol('t');A=s.eye(4);A[3,0]=t;A[3,1]=-t;TA=(L*s.kronecker_product(A,A)*Z).applyfunc(s.expand);assert(s.kronecker_product(A,A)*Z-Z*TA).applyfunc(s.expand)==s.zeros(16,12)
AA=(TA*C*TA.T).applyfunc(s.expand);nv=[AA[j,k]for j,k in D['free_pairs']];assert nv[0]==sv[0]and nv[1]==sv[1];assert s.expand(nv[8]-sv[8]+t*sv[1])==0;assert s.expand(nv[5]-sv[5]+t*sv[0])==0
zz={sv[0]:0,sv[1]:0}
for j in(2,3,4,5,8):assert s.expand((nv[j]-sv[j]).subs(zz))==0
for j,delta in {6:t*(sv[2]/2-sv[4]),7:t*(sv[2]/2-sv[4]-2*sv[5]),10:-2*t*sv[8],11:t*(sv[2]-sv[5]+sv[8])}.items():assert s.expand((nv[j]-sv[j]).subs(zz)-delta)==0
assert s.Matrix([D['weights'][1],D['weights'][11]]).det()==8
assert s.Matrix([D['weights'][2],D['weights'][6]]).det()==4
assert s.Matrix([D['weights'][4],(3,5)]).det()==4
# Complete two-parameter normal form and explicit graph presentation.
den=(1-4*n)**2-8*n*p;epsilon=1-6*n+8*n*n-4*n*p;vals={0:1/den,1:1,6:2*n/den,7:-s.Rational(1,2),9:2*n,10:s.Rational(1,2)-2*n,11:1-2*n,12:p,13:n};su={var:vals.get(j,0)for j,var in enumerate(sv)};CN=C.subs(su).applyfunc(s.cancel);assert s.cancel(P.subs(su)-epsilon/den)==0
G=s.Matrix([[0,0,0,0,(1-4*n+2*p)/(2*epsilon),-1/epsilon],[0,0,(4*n-1)/(2*den),2*n/den,0,0],[0,0,-s.Rational(1,2),-s.Rational(1,2),0,0],[0,-den/2,2*n,2*n,0,0],[0,den/2,-(4*n-1)/2,-(4*n-1)/2,0,0],[n,0,0,0,0,0]])
assert(CN[6:,:6]-G*CN[:6,:6]).applyfunc(s.cancel)==s.zeros(6);assert(CN[6:,6:]-G*CN[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
W=(Z*CN*Z.T).applyfunc(s.cancel)
for j,k,l,m in product(range(4),repeat=4):assert s.cancel(W[4*j+k,4*l+m]+s.I*W[4*k+l,4*m+j])==0
filtration={15:(7,3,15),7:(3,2,7),3:(2,0,9),9:(1,3,3),1:(0,0,1),2:(0,1,2)}
apolar=certify_apolar_multivariate_filtration(list(W),(n,p),filtration,den*epsilon,(0,0));print('ALL_PARAMETER_KOSZUL_PASS',flush=True)
# Full finite projection stabilizer and its normalized parameter involution.
J=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,1,1]]);assert J*J==s.eye(4);TJ=L*s.kronecker_product(J,J)*Z;assert Z*TJ==s.kronecker_product(J,J)*Z
CJ=(TJ*CN*TJ.T).applyfunc(s.cancel);jv=[CJ[j,k]for j,k in D['free_pairs']];assert jv[8]==0 and jv[0]==-1 and s.cancel(jv[1]+1/den)==0 and s.cancel(jv[11]+2*jv[13]-1)==0
nn=n/den;pp=2*n+2*n/den-p-2;new={n:nn,p:pp};assert s.cancel(jv[13]-nn)==0 and s.cancel(jv[12]-pp)==0
assert s.cancel(den.subs(new,simultaneous=True)-1/den)==0;assert s.cancel(epsilon.subs(new,simultaneous=True)-epsilon/den)==0
assert s.cancel(nn.subs(new,simultaneous=True)-n)==0 and s.cancel(pp.subs(new,simultaneous=True)-p)==0
# Equality of relation spaces follows from equality of the nonzero tensor lines.
z=s.Symbol('z');B=s.diag(1,1,z,z);TB=L*s.kronecker_product(B,B)*Z;target=CN.subs(new,simultaneous=True);difference=(TB*CJ*TB.T+z/den*target).applyfunc(s.cancel)
for co in difference:
 num=s.cancel(co).as_numer_denom()[0];assert s.rem(num,z*z+1/den,z)==0
flip=s.diag(1,1,-1,-1);TF=L*s.kronecker_product(flip,flip)*Z;assert(TF*CN*TF.T+CN).applyfunc(s.cancel)==s.zeros(12)
JJ=s.diag(1,1,s.I,s.I)*J;TJJ=L*s.kronecker_product(JJ,JJ)*Z;fixed=CN.subs(p,2*n-1).applyfunc(s.cancel);assert(TJJ*fixed*TJJ.T+s.I*fixed).applyfunc(s.cancel)==s.zeros(12);assert JJ**2==flip and JJ**4==s.eye(4)
# Fixed locus is exactly p=2n-1; this includes the n=0 boundary.
assert s.cancel((nn-n)-8*n*n*(1-2*n+p)/den)==0
assert s.expand((pp-p).subs(n,0)+2*(p+1))==0
assert s.expand(epsilon.subs(p,2*n-1)-(1-2*n))==0
cert={'status':'PASS','scope':'Complete simple3_flag_edge_eps1,all parameters and all isomorphisms/automorphisms;independent audit pending.','exact_primitive_replays':reports,'normal_coordinates':{str(j):str(co)for j,co in vals.items()},'domain':str(den*epsilon),'graph_matrix':[[str(co)for co in G.row(j)]for j in range(6)],'all_parameter_regularity':apolar,'parameter_involution':{'n':str(nn),'p':str(pp),'D_transform':'1/D','E_transform':'E/D'},'fixed_locus':'p=2n-1,n!=1/2','Aut_gr':{'off_fixed_locus':'Gm x C2,common scalars and flip(c,d)','fixed_locus':'Gm x C4,common scalars and diag(1,1,i,i)*J'},'limitations':['Independent audit,novelty search,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_simple_edge1_complete_certificate.json').write_text(json.dumps(cert,indent=2,default=str)+'\n');print('PASS:complete simpleedge1,wholeprincipalplane,alliso/Aut,sevenprimitiveQQreplays')
