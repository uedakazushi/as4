import json,sys,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
src=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));rec=next(r for r in src['all10_support_charts']if r['case']=='edge');t=s.symbols('t:12');u=s.symbols('u:12');D=s.diag(*([1]*5+[-s.I]*6));C0=D*s.Matrix(rec['B'])*D;units=[]
for v in t:
 co=[q for q in C0.diff(v)if q];unit=s.I if any(s.im(q)!=0 for q in co)else s.S.One;assert all(s.im(q/unit)==0 for q in co);units.append(unit)
C0=C0.subs({v:v/uu for v,uu in zip(t,units)},simultaneous=True).applyfunc(s.expand)
from itertools import combinations
selected=list(combinations(range(5),2))+[(0,9),(1,8)];Q=s.Matrix([C0[j,k]for j,k in selected]).jacobian(t);print('coorddet',Q.det(),flush=True);C=C0.subs(dict(zip(t,Q.inv()*s.Matrix(u))),simultaneous=True).applyfunc(s.expand);B=(D.inv()*C*D.inv()).applyfunc(s.expand)
a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K)
x,y,z,w=s.symbols('x y z w');M=s.Matrix([[x,y],[z,w]]);delta=M.det();S=-(x+w)/4;Delta=-s.I*(x-w)/2;DD=(delta+1)/2;EE=(delta-1)/(2*s.I);diff=(Delta-DD+EE)/2;r=(S-diff)/2;v=(S+diff)/2;ss=2*v+DD;tt=2*r+EE;aa=s.I*y/2;bb=-s.I*z/2;vals=[aa,0,ss,0,tt,0,0,bb,0,0,r,v];sub=dict(zip(u,vals));BM=B.subs(sub,simultaneous=True).applyfunc(s.expand)
F=2*u[0]*u[7]+u[2]*u[4]-2*u[4]*u[10]-2*u[2]*u[11]-4*u[10]*u[11];assert s.expand(F.subs(sub,simultaneous=True))==0
P=u[2]-2*u[11]+s.I*(u[4]-2*u[10]);QQ=s.conjugate(P).subs({s.conjugate(vv):vv for vv in u});assert s.expand(P.subs(sub,simultaneous=True)-delta)==0;assert s.expand(QQ.subs(sub,simultaneous=True)-1)==0
# Columns express cw=M(w)c, wd=-i M(dw), dc=i det(M)cd.
R=s.zeros(16,6);R[1,0]=1;R[4,0]=-1
for j in range(2):
 R[8+j,1+j]=1;R[4*j+3,3+j]=1
 for k in range(2):R[4*k+2,1+j]=-M[k,j];R[12+k,3+j]=s.I*M[k,j]
R[14,5]=1;R[11,5]=-s.I*delta
piv=[1,8,9,3,7,14];assert R[piv,:]==s.eye(6)
Fmat=Z*BM;assert(Fmat-R*Fmat[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
assert cyclic(s.Matrix(list(Z*BM*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
print('UNIVERSAL_SOURCE_RELATIONS_PASS',flush=True)
from functools import lru_cache
@lru_cache(None)
def pf(ix):
 if not ix:return s.S.One
 return s.expand(sum((-1)**j*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H0=s.factor(sum(rad[j]*C[j,5]for j in range(5)));h=s.factor(H0.subs(sub,simultaneous=True));print('H0',H0,'matrixH0',h,flush=True)
print('A',s.factor((u[4]+2*u[11]).subs(sub,simultaneous=True)),'B',s.factor((u[2]+2*u[10]).subs(sub,simultaneous=True)),'L',s.factor((u[2]+u[4]-2*u[10]-2*u[11]).subs(sub,simultaneous=True)),flush=True)
Path('work/289_matrix_family_draft.json').write_text(json.dumps({'selected':selected,'C':C.tolist(),'B_matrix':BM.tolist(),'matrix':M.tolist(),'coefficient_map':list(map(str,vals)),'relation_basis':R.tolist(),'pivot':piv,'H0':str(H0),'matrix_H0':str(h)},indent=2,default=str)+'\n')
