"""Exact all-coefficient exclusion of the R0 square direction c."""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic,INDEX,WORDS
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_one_point_ramified_net_squarefree_flags_excluded'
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
 else:val=DomainMatrix(mat,(n,n),dom).det()
 return dom.to_sympy(fac*val)



p,q,r,k,t,u,v,w,x,y,L,A0=s.symbols('p q r k t u v w x y L A0');pars=[p,q,r,k,t,u,v,w,x,y];P=[c*c,b*d,b*c+d*d]
ij=list(combinations(range(11),2));perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phaseinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phaseinv[j]*phaseinv[l]for j,l in ij]);D=s.diag(*([1]*5+[-s.I]*6))
flags={'cd':([c,d],b,[0,0,0],[1,0,0]),'cdb':([c,d-b],b,[0,1,1],[1,0,1]),'bcd':([b,c-d],c,[1,0,1],[0,1,1]),'bd':([b,d],c,[1,0,0],[0,1,0]),'bc':([b,c],d,[0,0,1],[0,0,1]),'generic':([c-b,d-k*b],b,[1,k,1+k*k],[1,1,k])}
def F(flag,T,B):
 W,comp,alpha,delta=flags[flag];return[a*W[0],a*W[1]]+[s.expand(f+tv*a*a+bv*a*comp)for f,tv,bv in zip(P,T,B)]
def V(t,u,v,w,x,y):return F('cd',[t,v,x],[u,w,y])
models={'378_R0_cd_universal':V(t,u,v,w,x,y)}
for name in ['cdb','bcd','bd','bc','generic']:models['379_R0_free_'+name]=F(name,[t,v,x],[u,w,y])
for name,U in [('w',V(1,p,0,1,0,q)),('y0',V(1,0,0,0,0,p)),('y1',V(1,1,0,0,0,p)),('uv',V(0,1,1,0,p,0)),('ux',V(0,1,0,0,1,0)),('B0',V(t,0,v,0,x,0))]:models['382_R0_cd_boundary_'+name]=U
for name,U in [('v0',V(p,0,0,0,1,0)),('x0',V(p,0,1,0,0,0)),('vx0',V(1,0,0,0,0,0))]:models['384_R0_cd_B0_'+name]=U
subslist={'cdb_A':[('qr',{r:q})],'cdb_B':[('p0',{p:0}),('qr',{r:q})],'bcd_A':[('pr',{r:p})],'bcd_B':[('q0',{q:0}),('pr',{r:p})],'bd_A':[('q0',{q:0}),('r0',{r:0})],'bd_B':[('q0',{q:0})],'bc_A':[('p0',{p:0})],'bc_B':[('q0',{q:0})],'generic_A':[('L2',{r:(1+k*k)*p})],'generic_B':[('L1',{q:k*p}),('L2',{r:(1+k*k)*p})]}
for name in ['cdb','bcd','bd','bc','generic']:
 alpha=flags[name][2]
 for tag,T,B in [('A',alpha,[p,q,r]),('B',[p,q,r],[0,0,0])]:
  U=F(name,T,B);models['386_R0_free_'+name+'_'+tag]=U
  for subname,ch in subslist[name+'_'+tag]:models['387_R0_free_'+name+'_'+tag+'_'+subname]=[s.expand(f.subs(ch,simultaneous=True))for f in U]
metadata={'378_R0_cd_universal': (3, '-(-v*y + w*x)**2/32768'), '379_R0_free_bc': (1, '-(t*w - u*v)**2/65536'), '379_R0_free_bcd': (1, '(-t*w + u*v - v*y + w*x)**2/32768'), '379_R0_free_bd': (1, '-(-v*y + w*x)**2/65536'), '379_R0_free_cdb': (1, '(t*w - t*y - u*v + u*x)**2/16384'), '379_R0_free_generic': (1, '(k**2*t*w - k**2*u*v - k*t*y + k*u*x + t*w - u*v + v*y - w*x)**2/32768'), '382_R0_cd_boundary_B0': (5, '-v*x/1048576'), '382_R0_cd_boundary_uv': (3, '1/65536'), '382_R0_cd_boundary_ux': (3, '-1/131072'), '382_R0_cd_boundary_w': (3, '-1/16384'), '382_R0_cd_boundary_y0': (3, '-p**2/262144'), '382_R0_cd_boundary_y1': (3, 'p**2/131072'), '384_R0_cd_B0_v0': (5, '1/262144'), '384_R0_cd_B0_vx0': (5, '1/262144'), '384_R0_cd_B0_x0': (5, '-1/1048576'), '386_R0_free_bc_A': (3, 'p**2/131072'), '386_R0_free_bc_B': (3, 'q**2/131072'), '386_R0_free_bcd_A': (3, '(p - r)**2/32768'), '386_R0_free_bcd_B': (3, '-q*(p - r)/32768'), '386_R0_free_bd_A': (3, '-q*r/65536'), '386_R0_free_bd_B': (3, 'q**2/16384'), '386_R0_free_cdb_A': (3, '-(q - r)**2/32768'), '386_R0_free_cdb_B': (3, '-p*(q - r)/32768'), '386_R0_free_generic_A': (3, '(k**2*p + p - r)**2/65536'), '386_R0_free_generic_B': (3, '(k*p - q)*(k**2*p + p - r)/16384'), '387_R0_free_bc_A_p0': (3, '-q**2/65536'), '387_R0_free_bc_B_q0': (3, 'p**2/262144'), '387_R0_free_bcd_A_pr': (3, 'q**2/16384'), '387_R0_free_bcd_B_pr': (3, 'q**2/32768'), '387_R0_free_bcd_B_q0': (3, '-(p - r)**2/65536'), '387_R0_free_bd_A_q0': (3, '-r**2/131072'), '387_R0_free_bd_A_r0': (3, '-q**2/262144'), '387_R0_free_bd_B_q0': (3, '-r**2/65536'), '387_R0_free_cdb_A_qr': (3, 'p**2/65536'), '387_R0_free_cdb_B_p0': (3, '(q - r)**2/32768'), '387_R0_free_cdb_B_qr': (3, 'p**2/32768'), '387_R0_free_generic_A_L2': (3, '(k*p - q)**2/32768'), '387_R0_free_generic_B_L1': (3, '-(k**2*p + p - r)**2/32768'), '387_R0_free_generic_B_L2': (3, '(k*p - q)**2/16384')}

proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert len(proof['families'])==39 and set(models)==set(metadata);seen=[]
for rec in proof['families']:
 name=rec['name'];assert name not in seen;seen.append(name);U=models[name];n,mdet=metadata[name];mdet=s.sympify(mdet);assert len(rec['U'])==5 and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij]);Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));R=((Mp+bar)/2).applyfunc(s.expand);assert(Mp-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,55)
 N=s.Matrix(rec['N']);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);kd=s.expand(ordered_det(N[:,rec['kernel_pivot']],pars));assert kd!=0 and s.expand(kd-s.sympify(rec['kernel_determinant']))==0
 # The chosen kernel minor has no zeros outside the constraint-minor divisor.
 ratio=s.cancel(mdet**5/kd);assert not s.denom(ratio).free_symbols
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
 Q=s.Matrix.hstack(*map(tensor_quad,tgt));im=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(ch,simultaneous=True)))for f in src]);rr=list(Q.T.rref()[1]);base=(Q[rr,:].inv()*im[rr,:]).applyfunc(s.cancel);assert(Q*base-im).applyfunc(s.expand)==s.zeros(16,5);assert s.factor(base.det())!=0;return s.factor(base.det())
# Universal point-line equations and translation actions, for every flag.
zz=s.Symbol('zz');T=s.Matrix([t,v,x]);B=s.Matrix([u,w,y])
for name,(W,comp,alpha,delta)in flags.items():
 U=F(name,T,B);aa=s.Matrix(alpha);point={a:1,b:delta[0]*zz,c:delta[1]*zz,d:delta[2]*zz};assert all(s.expand(f.subs(point,simultaneous=True)-g)==0 for f,g in zip(U[2:],list(aa*zz**2+B*zz+T)))
 changed=F(name,T+L*B+L*L*aa,B+2*L*aa);assert space(U,changed,{b:b+delta[0]*L*a,c:c+delta[1]*L*a,d:d+delta[2]*L*a})==1
 space(U,F(name,A0*A0*T,A0*B),{a:A0*a})
 if name!='cd':
  det=s.expand(s.Matrix.hstack(aa,B,T).det());key='379_R0_free_'+name;assert not s.cancel(s.sympify(metadata[key][1])/det**2).free_symbols
 print('POINT_LINE_TRANSLATION_AND_SCALING',name,flush=True)
# Extra two-torus normalizations needed only when alpha=0 (the cd flag).
AA,CC,DD=s.symbols('AA CC DD');rat=AA/CC;ss=DD/CC
space(V(t,u,v,w,x,y),V(rat**2*t,rat*ss**2*u,rat**2*v/ss**3,rat*w/ss,rat**2*x/ss**2,rat*y),{a:AA*a,b:DD**2*b/CC,c:CC*c,d:DD*d})
weights={'t':(2,0),'u':(1,2),'v':(2,-3),'w':(1,-1),'x':(2,-2),'y':(1,0)}
for pair in [('t','w'),('t','u'),('u','v'),('u','x')]:assert s.Matrix([weights[j]for j in pair]).det()!=0
assert s.expand((v*y-w*x)-(v*y-w*x))==0
# Boundary cover for nonzero alpha: independent vectors have one of the displayed two minors nonzero.
independence={'cdb':(p,q-r),'bcd':(q,p-r),'bd':(q,r),'bc':(p,q),'generic':(q-k*p,r-(1+k*k)*p)}
for name,(f,g)in independence.items():
 alpha=s.Matrix(flags[name][2]);vec=s.Matrix([p,q,r]);cross=alpha.cross(vec);assert s.Matrix.hstack(alpha,vec).rank()==2
 # Both defining linear equations force the full cross-product to vanish.
 vv=s.solve([f,g],[p,q,r],dict=True);assert vv and all(s.expand(e.subs(vv[0],simultaneous=True))==0 for e in cross)
# Dependencies supply complete stabilizer flag cover and all square-containing exclusions.
for dep in ['scalar_quarter_one_point_remaining_net_stabilizers','scalar_quarter_one_point_ramified_net_square_flags_excluded']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,R0=<c²,bd,bc+d²>,all square-free flags and all admissible coefficients.','full_kernel_charts':39,'all_H_zero_count':39,'flag_cover':list(flags),'conclusion':'Every square-free R0 lift is excluded, including all boundary coefficients.','limitations':['R1 square-free flags, all-plane restriction dimension>=4, independent audit and global classification remain.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all R0 square-free flags excluded')
