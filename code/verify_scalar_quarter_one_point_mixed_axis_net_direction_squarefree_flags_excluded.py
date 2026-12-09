"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_direction_squarefree_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
def V(qq,tt,uu,vv,ww,xx,yy):return[a*(c-qq*b),a*d,b*c+tt*a*a+uu*a*b,d*(b-c)+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
def G(qq,tt,vv,ww,xx,yy):return V(qq,tt,0,vv,ww,xx,yy)
def G0(tt,uu,vv,ww,xx,yy):return V(0,tt,uu,vv,ww,xx,yy)
def detpoly(B,pars):
 dom=s.QQ_I.poly_ring(*pars);M=DomainMatrix.from_Matrix(B.applyfunc(s.expand)).convert_to(dom).to_list();n=len(M);factor=dom.one
 while n:
  rn=[sum(bool(v)for v in row)for row in M];cn=[sum(bool(M[i][j])for i in range(n))for j in range(n)]
  choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(n)for j in range(n)if M[i][j] and M[i][j].is_ground]
  if not choices:break
  _,i,j=min(choices)
  if i:M[0],M[i]=M[i],M[0];factor=-factor
  if j:
   for row in M:row[0],row[j]=row[j],row[0]
   factor=-factor
  p=M[0][0];factor*=p;inv=dom.exquo(dom.one,p);top=M[0];M=[[M[i][j]-M[i][0]*inv*top[j]if M[i][0]and top[j]else M[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 value=dom.one if not n else DomainMatrix(M,(n,n),dom).det();return dom.to_sympy(factor*value)
def minor(M,rec,pars,expected,n):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=ordered_det(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)





def ordered_det(B,pars):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(B).convert_to(dom).to_list();fac=dom.one;n=len(mat)
 while n and mat[0][0]and mat[0][0].is_ground:
  p=mat[0][0];fac*=p;inv=dom.exquo(dom.one,p);top=mat[0];mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 if n<=4:
  from itertools import permutations
  val=dom.zero
  for perm in permutations(range(n)):
   term=dom.one
   for i,j in enumerate(perm):term*=mat[i][j]
   val+=(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))*term
 else:val=DomainMatrix(mat,(n,n),dom).det()
 return dom.to_sympy(fac*val)
from verify_scalar_large_commutators import INDEX,WORDS
k=s.Symbol('k');perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phinv[j]*phinv[l]for j,l in ij])
def constraint_minor(M,rec,pars,expected,n):
 if 'real_constraint_rows'in rec:
  Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));RR=((Mp+bar)/2).applyfunc(s.expand);assert(Mp-RR+s.I*RR[perm,:]).applyfunc(s.expand)==s.zeros(256,55);rows,cols=rec['real_constraint_rows'],rec['real_constraint_cols'];assert len(rows)==len(cols)==55-n;val=ordered_det(RR[rows,cols],pars);assert s.expand(val-expected)==0
 else:minor(M,rec,pars,expected,n)
p0,q0,r0,h0=s.symbols('p0 q0 r0 h0')
def V(k,t,u,v,x,y):return[a*b,a*(c+k*d),c*c+t*a*a+u*a*d,d*d+v*a*a,b*(c+d)+x*a*a+y*a*d]
modeldata=[]
def add(name,p):modeldata.append(('D1_dir_'+name,V(*p)))
add('A',(k,p0,1,q0,r0,1));add('B',(k,p0,1,q0,1,0));add('C',(k,p0,1,q0,0,0));add('D',(k,1,0,p0,q0,1));add('E',(k,1,0,p0,1,0));add('F',(k,1,0,p0,0,0));add('G',(k,0,0,1,p0,1));add('H',(k,0,0,1,1,0));add('I',(k,0,0,1,0,0));add('J',(k,0,0,0,1,1));add('K',(k,0,0,0,1,0))
add('Bkm1',(-1,p0,1,q0,1,0));add('N0',(-1,p0,0,p0+1,0,0));add('N1',(-1,p0,0,p0+1,0,1));add('P',(-1,1,0,1,p0,1));add('Q',(-1,1,0,1,1,0));add('Jkm1',(-1,0,0,0,1,1));add('Kkm1',(-1,0,0,0,1,0));add('Bk1',(1,p0,1,q0,1,0));add('Gk0',(0,0,0,1,p0,1))
add('AF1',(k,p0,1,q0,p0-k*k*q0,1));add('AF2',(k,(1-k*k)*r0*r0+q0+r0,1,q0,r0,1));add('DF',(k,1,0,1+(k*k-1)*q0*q0,q0,1))
modeldata.append(('D1_dir_DT',[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+q0*a*a+a*d]))
for e in [1,-1]:modeldata.append(('D1_dir_ET'+str(e),[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+e*a*a,b*(c+d)+a*a]))
add('AF2k0',(0,r0*r0+q0+r0,1,q0,r0,1));modeldata.append(('D1_dir_DT0',[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+a*d]));add('DTk1',(1,1,0,1,p0,1));modeldata.append(('D1_dir_Gcurve',[a*b,a*((h0*h0-1)*c+(h0*h0+1)*d),c*c,d*d+a*a,2*h0*b*(c+d)+(h0*h0-1)*a*a+2*h0*a*d]));add('AF2k0rhalf',(0,q0-s.Rational(1,4),1,q0,-s.Rational(1,2),1))
metadata={'D1_dir_A': (1, '2*I', '-(k + 1)*(-k**2*q0 + p0 - r0)**2*(k**2*r0**2 + p0 - q0 - r0**2 - r0)/32768'), 'D1_dir_B': (1, '2*I', '-(k - 1)*(k + 1)**2/32768'), 'D1_dir_C': (5, '64', '1/262144'), 'D1_dir_D': (1, '4', '(k + 1)*(k**2*p0 - 1)**2*(-k**2*q0**2 + p0 + q0**2 - 1)/16384'), 'D1_dir_E': (3, '-16*(k**2*p0 - 1)', '(k + 1)**2*(k**2*p0 - 1)*(k**2*p0 + 1)/16384'), 'D1_dir_F': (5, '16', '-(k**2*p0 - 1)**2/262144'), 'D1_dir_G': (1, '2*I', '-k**4*(k + 1)*(k**2*p0**2 - p0**2 - 1)/32768'), 'D1_dir_H': (3, '128*I', '-(k + 1)**2/16384'), 'D1_dir_I': (5, '32', '-k**4/131072'), 'D1_dir_J': (3, '16*I', '(k + 1)**2/16384'), 'D1_dir_K': (3, '-8', '-(k + 1)**2/16384'), 'D1_dir_Bkm1': (2, '1', '-1/16384'), 'D1_dir_N0': (5, '4', '-1/262144'), 'D1_dir_N1': (2, '1', '1/32768'), 'D1_dir_P': (5, '4', '1/65536'), 'D1_dir_Q': (5, '4', '1/8192'), 'D1_dir_Jkm1': (5, '4', '1/131072'), 'D1_dir_Kkm1': (5, '4', '1/8192'), 'D1_dir_Bk1': (2, '4', '1/8192'), 'D1_dir_Gk0': (3, '1', 'p0**2/131072 + 1/131072'), 'D1_dir_AF1': (3, '-32*I', '-(k + 1)**2*(k**4*q0**2 - 2*k**2*p0*q0 + p0**2 + q0)/65536'), 'D1_dir_AF2': (2, '-2*k**2*(k - 1)', 'k*(k - 1)**2*(k + 1)**3*(q0 + r0**2)**2/32768'), 'D1_dir_DF': (2, '8', '-(k - 1)*(k + 1)**3*(k**2*q0**2 + 1)**2/16384'), 'D1_dir_DT': (3, '-k**5', 'k**14*q0**2*(k - 1)*(k + 1)**2*(k**2*q0**2 + 1)/32768'), 'D1_dir_ET1': (3, '-k**5', 'k**16*(k - 1)*(k + 1)**2/16384'), 'D1_dir_ET-1': (3, '-k**6', 'k**16*(k - 1)*(k + 1)**2/16384'), 'D1_dir_AF2k0': (2, '2', '-(q0 + r0**2)**2*(2*r0 + 1)/16384'), 'D1_dir_DT0': (3, '-k**5', 'k**14*(k + 1)**2/32768'), 'D1_dir_DTk1': (3, '1', '-p0**2/8192 - 1/8192'), 'D1_dir_Gcurve': (2, '-2*h0**2*(h0**2 + 1)**2', '-h0**10*(h0 - 1)**4*(h0 + 1)**4*(h0**2 + 1)**6/32'), 'D1_dir_AF2k0rhalf': (2, '2', '-(4*q0 + 1)**2/1048576')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==31
hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[k,p0,q0,r0,h0];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;constraint_minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,l)in zip(N.T*s.Matrix(z),ij):T[j,l]=val;T[l,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)
assert len(hzero)==31 and set(checked)==set(models)
a,b,c,d=Y;k,t,u,v,w,x,y,A,B,C=s.symbols('k t u v w x y A B C')
def V(k,t,u,v,x,y):return[a*b,a*(c+k*d),c*c+t*a*a+u*a*d,d*d+v*a*a,b*(c+d)+x*a*a+y*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
full=[a*b,a*(c+k*d),c*c+t*a*a+u*a*d,d*d+v*a*a+w*a*d,b*(c+d)+x*a*a+y*a*d]
assert space(full,V(k,t+k*k*w*w/4-u*w/2,u-k*k*w,v-w*w/4,x-y*w/2,y),{c:c+k*w*a/2,d:d-w*a/2})==1
space(V(k,t,u,v,x,y),V(k,A*A*t/C**2,A*u/C,A*A*v/C**2,A*A*x/(B*C),A*y/B),{a:A*a,b:B*b,c:C*c,d:C*d})
weights=[[1,0],[1,-1],[2,-1],[2,0]] # u,y,x,t or v in A/C,B/C.
for pair in [(0,1),(0,2),(3,1),(3,2),(2,1)]:assert s.Matrix([weights[j]for j in pair]).rank()==2
assert [s.expand(f.subs({a:1,b:0,c:-k*d}))for f in V(k,t,u,v,x,y)[2:]]==[k*k*d*d+t+u*d,d*d+v,x+y*d]
assert s.expand((k*k*d*d+t+u*d)-k*k*(d*d+v))==t-k*k*v+u*d
print('DIRECTION_FLAG_ALL_GRAPH_NORMALIZATIONS_WEIGHTS_AND_BASE_EQUATIONS_PASS')
X=s.Symbol('X')
assert space(V(-1,t,u,v,x,y),V(-1,t,u,v,x+X*(v-t),y-X*u),{b:b+X*(c-d)})==1
assert space(V(-1,t,u,v,x,y),V(-1,t,u,v,x+y*(v-t)/u,0),{b:b+y*(c-d)/u})==1
assert space(V(-1,t,0,v,x,y),V(-1,t,0,v,0,y),{b:b-x*(c-d)/(v-t)})==1
# k=1 of the E family restricts to the already excluded D0 plane net.
p0=s.Symbol('p0');P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in V(1,1,0,p0,1,0)]);Q=s.Matrix.hstack(*map(tensor_quad,[a*a,a*b,c*c]));T=s.Matrix([[0,0,1,p0,1],[1,0,0,0,0],[0,0,1,1,0]]);assert Q*T==P and T[:,[4,0,2]].det()==1
print('K_MINUS_ONE_ALL_CASES_REDUCED_TO_B_C_N_P_Q_J_K_AND_E_K1_TO_D0_PASS')

p0,q0,r0,h0=s.symbols('p0 q0 r0 h0')
T=p0-k*k*q0;FA=T-r0;FB=(k*k-1)*r0*r0+p0-q0-r0;JA=T*T+q0
assert s.expand(FB.subs(p0,k*k*q0+r0)-(k*k-1)*(q0+r0*r0))==0
assert s.expand(FB.subs(p0,(1-k*k)*r0*r0+q0+r0))==0
assert s.expand(JA.subs(p0,(1-k*k)*r0*r0+q0+r0).subs(q0,-r0*r0))==0
TD=1-k*k*p0;FD=p0+(1-k*k)*q0*q0-1
assert s.expand(k*k*FD+TD-(1-k*k)*(1+k*k*q0*q0))==0
assert s.expand(TD.subs(p0,1+(k*k-1)*q0*q0)-(1-k*k)*(1+k*k*q0*q0))==0
# Rational parametrization covers the G boundary (k²-1)p²=1.
f=(k*k-1)*p0*p0-1;hh=(k+1)*p0
assert s.expand(hh*hh-1-2*hh*p0-f)==0
assert s.expand((hh*hh+1)-k*(hh*hh-1)+(k+1)*f)==0
kk=(h0*h0+1)/(h0*h0-1);pp=(h0*h0-1)/(2*h0)
assert s.cancel((kk*kk-1)*pp*pp-1)==0
GG=[a*b,a*((h0*h0-1)*c+(h0*h0+1)*d),c*c,d*d+a*a,2*h0*b*(c+d)+(h0*h0-1)*a*a+2*h0*a*d]
PP=s.Matrix.hstack(*map(tensor_quad,GG));QQ=s.Matrix.hstack(*map(tensor_quad,V(kk,0,0,1,pp,1)));assert(PP-QQ*s.diag(1,h0*h0-1,1,1,2*h0)).applyfunc(s.cancel)==s.zeros(16,5)
# At h²+1=0, an explicit extra base point contradicts one-support admissibility.
for poly in GG:
 val=s.cancel(poly.subs({a:1,b:0,c:0,d:-pp},simultaneous=True));num=s.fraction(val)[0];assert s.rem(num,h0*h0+1,h0)==0
# The remaining denominator-free rescalings used in DT/ET preserve quadratic spaces.
for yv in [q0,0]:
 sc=[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+q0*a*a+a*d]if yv==q0 else[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+a*d]
 vv=V(k,1,0,1/(k*k),q0 if yv==q0 else 0,1)
 assert(s.Matrix.hstack(*map(tensor_quad,sc))-s.Matrix.hstack(*map(tensor_quad,vv))*s.diag(1,1,1,k*k,1)).applyfunc(s.cancel)==s.zeros(16,5)
for ev in [1,-1]:
 sc=[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+ev*a*a,b*(c+d)+a*a];vv=V(k,1,0,ev/(k*k),1,0);assert(s.Matrix.hstack(*map(tensor_quad,sc))-s.Matrix.hstack(*map(tensor_quad,vv))*s.diag(1,1,1,k*k,1)).applyfunc(s.cancel)==s.zeros(16,5)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D1 plane net,square-free direction family U cap aV=<ab,a(c+kd)>;the d-axis is included by c,d exchange.','normal_model_count':11,'full_kernel_chart_count':31,'all_H_zero_count':31,'conclusion':'All direction parameters,all graph coefficients and every admissible boundary are excluded.','boundary_cover':['k=-1:seven full normal forms plus global C','k=1:B full kernel,A_F1,D_T and E planeD0','A two hypersurfaces and k0 half-value boundary','D two hypersurfaces,q0 and k1 intersections','E two reciprocal curves','G hyperbola parametrization and k0 inadmissible points'],'limitations':['Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: every square-free direction flag of the mixed-axis net is excluded')
