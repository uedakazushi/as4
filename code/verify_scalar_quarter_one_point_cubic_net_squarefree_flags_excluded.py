"""Exact all-coefficient exclusion of the R0 square direction c."""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic,INDEX,WORDS
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_one_point_cubic_net_squarefree_flags_excluded'
a,b,c,d=Y;u,v,z,w,x,y=s.symbols('u v z w x y')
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
 else:
  # Division-free subset determinant avoids multivariate polynomial gcd swell.
  values={0:dom.one}
  for i in range(n):
   nxt={}
   for mask,value in values.items():
    for j in range(n):
     if mask&(1<<j)or not mat[i][j]:continue
     key=mask|(1<<j);term=value*mat[i][j]
     if (mask>>(j+1)).bit_count()%2:term=-term
     nxt[key]=nxt.get(key,dom.zero)+term
   values=nxt
  val=values.get((1<<n)-1,dom.zero)
 return dom.to_sympy(fac*val)




p,q,r,k,h,t,u,v,w,x,y,L,A0=s.symbols('p q r k h t u v w x y L A0');pars=[p,q,r,k,h,t,u,v,w,x,y];P=[c*d,b*c+d*d,b*d+c*c]
ij=list(combinations(range(11),2));perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phaseinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phaseinv[j]*phaseinv[l]for j,l in ij]);D=s.diag(*([1]*5+[-s.I]*6))
flags={'b':([c-k*b,d-h*b],b,[k*h,k+h*h,h+k*k],[1,k,h]),'c':([b,d-k*c],c,[k,k*k,1],[0,1,k]),'cd':([c,d],b,[0,0,0],[1,0,0])}
def F(flag,T,B):
 W,comp,alpha,delta=flags[flag];return[a*W[0],a*W[1]]+[s.expand(f+tv*a*a+bv*a*comp)for f,tv,bv in zip(P,T,B)]
alpha=flags['b'][2];ac=flags['c'][2];models={}
for name,flag in [('bchart','b'),('cchart','c')]:
 aa=flags[flag][2]
 for tag,T,B in [('full',[t,v,x],[u,w,y]),('A',aa,[p,q,r]),('B',[p,q,r],[0,0,0])]:models['388_R1_free_'+name+'_'+tag]=F(flag,T,B)
models['388_R1_free_cd']=F('cd',[t,v,x],[u,w,y])
def add(num,name,U):models[str(num)+'_R1_'+name]=U
for tag,ch in [('A_g0',{q:k*k*r}),('A_f0',{q:k*p})]:add(391,'c_'+tag,[s.expand(f.subs(ch,simultaneous=True))for f in F('c',ac,[p,q,r])])
for tag,ch in [('B_f0',{p:k*r}),('B_g0',{q:k*k*r})]:add(391,'c_'+tag,[s.expand(f.subs(ch,simultaneous=True))for f in F('c',[p,q,r],[0,0,0])])
add(391,'bA_L1',F('b',alpha,[k*h*p,(k+h*h)*p,r]));add(391,'bA_L2',F('b',alpha,[p,(k+h*h)*q,(h+k*k)*q]));add(391,'bA_V0q0',[s.expand(f.subs(k,-h*h))for f in F('b',alpha,[p,0,r])]);add(391,'bA_exception',[s.expand(f.subs({k:-1,h:-1},simultaneous=True))for f in F('b',alpha,[p,q,r])])
add(391,'bB_p0q1',F('b',[0,1,r],[0,0,0]));add(391,'bB_p0q0r1',F('b',[0,0,1],[0,0,0]));add(391,'bB_L3',F('b',[k*h*p,q,(h+k*k)*p],[0,0,0]))
add(391,'cd_A',F('cd',[0,0,p],[1,q,r]));add(391,'cd_B',F('cd',[1,q,r],[0,0,p]));add(391,'cd_C',F('cd',[0,v,x],[0,w,y]));add(391,'cd_D',F('cd',[t,v,x],[0,0,0]))
add(392,'cB_k0p0',[f.subs(k,0)for f in F('c',[0,q,r],[0,0,0])]);add(392,'bA_L1_k0',[s.expand(f.subs(k,0))for f in F('b',alpha,[0,h*h*p,r])]);add(392,'bA_V0_extra',[s.expand(f.subs(k,-h*h))for f in F('b',alpha,[p,0,-h*p])])
for name,B in [('q0',[p,0,r]),('r0',[p,q,0])]:add(392,'bA_exception_'+name,[s.expand(f.subs({k:-1,h:-1},simultaneous=True))for f in F('b',alpha,B)])
add(392,'bB_p0q1_rk',F('b',[0,1,k],[0,0,0]));add(392,'bB_p0q1_k0',[s.expand(f.subs(k,0))for f in F('b',[0,1,r],[0,0,0])]);add(392,'bB_p0q0r1_k0',[s.expand(f.subs(k,0))for f in F('b',[0,0,1],[0,0,0])]);add(392,'bB_p0q0r1_V0',[s.expand(f.subs(k,-h*h))for f in F('b',[0,0,1],[0,0,0])]);add(392,'cd_D_t0',F('cd',[0,p,1],[0,0,0]));add(392,'cd_D_vx0',F('cd',[1,0,0],[0,0,0]))
add(393,'bB_hk1',[a*(c-k*b),a*(k*d-b),c*d,b*c+d*d+a*a,b*d+c*c+k*a*a]);add(393,'bB_k0r0',[a*c,a*(d-h*b),c*d,b*c+d*d+a*a,b*d+c*c])
metadata={'388_R1_free_bchart_A': (3, 'h**2*(h**2*p - h*k*q + k*p)*(-h**2*r + h*q + k**2*q - k*r)/65536'), '388_R1_free_bchart_B': (3, '-p*(-h*k*r + h*p + k**2*p)**2/32768'), '388_R1_free_bchart_full': (1, '-(h*t - k*v + x)*(-h**2*t*y + h**2*u*x + h*k*v*y - h*k*w*x + h*t*w - h*u*v + k**2*t*w - k**2*u*v - k*t*y + k*u*x)**2/32768'), '388_R1_free_cchart_A': (3, '(k*p - q)*(-k**2*r + q)/32768'), '388_R1_free_cchart_B': (3, '-(-k*r + p)*(-k**2*r + q)/32768'), '388_R1_free_cchart_full': (1, '-(-k**2*t*y + k**2*u*x + k*v*y - k*w*x + t*w - u*v)**2/16384'), '388_R1_free_cd': (3, '(t*w - u*v)*(-t*y + u*x)/32768'), '391_R1_bA_L1': (3, 'h**3*k*(h**2 + k)*(h*p + k**2*p - r)**2/65536'), '391_R1_bA_L2': (3, '-h**2*(h**2 + k)**2*(-h*k*q + p)**2/65536'), '391_R1_bA_V0q0': (3, 'h**3*(h*p + r)*(h**3*p + h**2*r + p)**2/32768'), '391_R1_bA_exception': (3, 'q*r/16384'), '391_R1_bB_L3': (3, '-h**3*k**3*p*(h**2*p + k*p - q)**2/32768'), '391_R1_bB_p0q0r1': (3, '-h*k*(h**2 + k)/131072'), '391_R1_bB_p0q1': (3, '-h**3*k*(-k + r)*(h*r - 1)/32768'), '391_R1_c_A_f0': (3, '(-k*r + p)**2/32768'), '391_R1_c_A_g0': (3, '-(-k*r + p)**2/32768'), '391_R1_c_B_f0': (3, '-k*(-k**2*r + q)**2/65536'), '391_R1_c_B_g0': (3, '-(-k*r + p)**2/32768'), '391_R1_cd_A': (3, '-p**2/131072'), '391_R1_cd_B': (3, '-p**2/65536'), '391_R1_cd_C': (3, '(-v*y + w*x)**2/262144'), '391_R1_cd_D': (5, 't*x/65536'), '392_R1_bA_L1_k0': (3, '-h**4*(h*p - r)**2/262144'), '392_R1_bA_V0_extra': (3, '-h**2*p**2/32768'), '392_R1_bA_exception_q0': (3, '-r**2/8192'), '392_R1_bA_exception_r0': (3, '-q**2/16384'), '392_R1_bB_p0q0r1_V0': (3, 'h**6/131072'), '392_R1_bB_p0q0r1_k0': (3, 'h**4/65536'), '392_R1_bB_p0q1_k0': (3, 'h**3*r**2*(h*r - 1)**2/262144'), '392_R1_bB_p0q1_rk': (3, 'h**3*k*(h*k - 1)**2/32768'), '392_R1_cB_k0p0': (3, 'q**2/524288'), '392_R1_cd_D_t0': (5, '-1/262144'), '392_R1_cd_D_vx0': (5, '-1/262144'), '393_R1_bB_hk1': (3, 'k**6/32768'), '393_R1_bB_k0r0': (3, 'h**2/65536')}
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert len(proof['families'])==35 and set(models)==set(metadata);seen=[]
for rec in proof['families']:
 name=rec['name'];assert name not in seen;seen.append(name);U=models[name];n,mdet=metadata[name];mdet=s.sympify(mdet);assert len(rec['U'])==5 and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij]);Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));R=((Mp+bar)/2).applyfunc(s.expand);assert(Mp-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,55)
 N=s.Matrix(rec['N']);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);kd=s.expand(ordered_det(N[:,rec['kernel_pivot']],pars));assert kd!=0 and s.expand(kd-s.sympify(rec['kernel_determinant']))==0
 # The chosen kernel minor has no zeros outside the constraint-minor divisor.
 freeblock=N[:,rec['kernel_pivot']];den=freeblock[0,0];assert freeblock==den*s.eye(n);ratio=s.cancel(mdet/den);assert not s.denom(ratio).free_symbols
 rows,cols=rec['real_constraint_rows'],rec['real_constraint_cols'];assert len(rows)==len(cols)==55-n and s.expand(ordered_det(R[rows,cols],pars)-mdet)==0
 C0=s.zeros(11);co=s.symbols('z0:'+str(n))
 for val,(j,l)in zip(N.T*s.Matrix(co),ij):C0[j,l]=val;C0[l,j]=-val
 C0=(D*C0*D).applyfunc(s.expand);assert C0==s.Matrix(rec['C'])
 def pf4(ix):
  j,l,m,h=ix;return s.expand(C0[j,l]*C0[m,h]-C0[j,m]*C0[l,h]+C0[j,h]*C0[l,m])
 rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C0[j,5+l]for j in range(5)))for l in range(6)];assert H==[0]*6
 print('FULL_KERNEL_AND_H_ZERO',name,flush=True)
assert set(seen)==set(models)
def space(src,tgt,ch):
 Q=s.Matrix.hstack(*map(tensor_quad,tgt));im=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(ch,simultaneous=True)))for f in src]);pair=next(pair for pair in [(2,3),(1,3),(1,2)]if s.expand(Q[list(pair),:2].det())!=0);rr=list(pair)+[11,6,7];base=(Q[rr,:].inv(method='DM')*im[rr,:]).applyfunc(s.cancel);assert(Q*base-im).applyfunc(s.expand)==s.zeros(16,5);assert s.factor(base.det())!=0;return s.factor(base.det())

# Universal point-line translation and scaling, now for both R1 flag families and cd.
zz=s.Symbol('zz');T=s.Matrix([t,v,x]);B=s.Matrix([u,w,y])
for name,(W,comp,aa,delta)in flags.items():
 U=F(name,T,B);alpha0=s.Matrix(aa);point={a:1,b:delta[0]*zz,c:delta[1]*zz,d:delta[2]*zz};assert all(s.expand(f.subs(point,simultaneous=True)-g)==0 for f,g in zip(U[2:],list(alpha0*zz**2+B*zz+T)))
 assert space(U,F(name,T+L*B+L*L*alpha0,B+2*L*alpha0),{b:b+delta[0]*L*a,c:c+delta[1]*L*a,d:d+delta[2]*L*a})==1
 space(U,F(name,A0*A0*T,A0*B),{a:A0*a});print('POINT_LINE_ACTIONS',name,flush=True)
# The only additional generic b-chart factor is avoidable by three exact translates.
alpha0=s.Matrix(flags['b'][2]);det0=s.expand(s.Matrix.hstack(alpha0,B,T).det());linear=h*t-k*v+x;assert s.expand(s.sympify(metadata['388_R1_free_bchart_full'][1])+linear*det0**2/32768)==0
TT=T+L*B+L*L*alpha0;BB=B+2*L*alpha0;assert s.expand(s.Matrix.hstack(alpha0,BB,TT).det()-det0)==0
ll=s.expand(h*TT[0]-k*TT[1]+TT[2]);assert s.expand(ll.subs(L,1)+ll.subs(L,-1)-2*ll.subs(L,0)-2*h)==0
alpha0=s.Matrix(flags['c'][2]);det0=s.expand(s.Matrix.hstack(alpha0,B,T).det());assert s.expand(s.sympify(metadata['388_R1_free_cchart_full'][1])+det0**2/16384)==0
# Exchange c,d: flag parameters k,h and the second/third quadrics exchange exactly.
for flag in ['b','cd']:
 target=F(flag,[t,x,v],[u,y,w]);target=[f.subs({k:h,h:k},simultaneous=True)for f in target]if flag=='b'else target
 assert space(F(flag,T,B),target,{c:d,d:c})==1
# Exact cubic rotation, reduced in Q[zz]/(zz²+zz+1), for the exceptional V=W=0 flag orbit.
def red(e):return s.rem(s.expand(e),zz*zz+zz+1,zz)
source=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs({c:zz*c,d:zz*zz*d},simultaneous=True)))for f in F('b',T,B)]);target=F('b',[t,zz*zz*v,zz*x],[u,zz*zz*w,zz*y]);target=[f.subs({k:zz*zz*k,h:zz*h},simultaneous=True)for f in target];Q=s.Matrix.hstack(*map(tensor_quad,target));assert(source-Q*s.diag(zz,zz*zz,1,zz,zz*zz)).applyfunc(red)==s.zeros(16,5)
# Algebraic boundary identities used in the cover proof.
V0=k+h*h;W0=h+k*k;a1=k*h;pv,qv,rv=s.symbols('pv qv rv');cross=s.Matrix([a1,V0,W0]).cross(s.Matrix([pv,qv,rv]));L1=V0*pv-a1*qv;L2=W0*qv-V0*rv;L3=W0*pv-a1*rv
assert cross==s.Matrix([-L2,L3,-L1]);assert s.expand((V0*L3-W0*L1-a1*L2))==0
J=(1+h**3)*p+h*h*r;assert s.expand(L3.subs({k:-h*h,pv:p,rv:r},simultaneous=True)-h*J)==0;assert s.expand(J.subs(r,-h*p)-p)==0
assert s.expand((k+h*h).subs(k,-h*h))==0 and s.expand((h+k*k).subs(k,-h*h)-h*(h**3+1))==0
# cd-rank-two boundary normalizations; b-translation eliminates t when u nonzero.
assert space(F('cd',[t,0,x],[u,w,y]),F('cd',[0,-t*w/u,x-t*y/u],[u,w,y]),{b:b-t*a/u})==1
for dep in ['scalar_quarter_one_point_remaining_net_stabilizers','scalar_quarter_one_point_cubic_net_square_flags_excluded','scalar_quarter_one_point_ramified_net_squarefree_flags_excluded']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,R1=<cd,bc+d²,bd+c²>,every square-free flag and all admissible lift coefficients.','full_kernel_charts':35,'all_H_zero_count':35,'flag_cover':['W=<c-kb,d-hb>,all k,h; k=h=0 is cd','W=<b,d-kc>,all k; remaining axis by exchange'],'conclusion':'Every square-free R1 lift is excluded, including all flags and all boundary parameters.','limitations':['All-plane restriction dimensions4,5, independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all R1 square-free flags excluded')
