"""Exclude the N3 finite two-point square-free flag <ab,ad> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_transverse_bd_flag_excluded';proof=json.loads(__import__('gzip').decompress((ROOT/'research_inputs'/f'{SLUG}_witness.json.gz').read_bytes()));a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=detpoly(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)





from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
def Vb(tt,uu,vv,ww,xx,yy):return[a*b,a*d,b*c+tt*a*a+uu*a*c,c*d+vv*a*a+ww*a*c,d*d+xx*a*a+yy*a*c]
models=[('w1_11',Vb(1,0,0,1,x,1),[x],4,-2,-4*s.I),('w1_10',Vb(1,0,0,1,x,0),[x],7,-32*(x-1)**4,-(x-1)**2/4),('w1_01',Vb(0,0,0,1,x,1),[x],5,2,(1+s.I)*x**3/2),('w1_00',Vb(0,0,0,1,x,0),[x],7,-4*(x-1),s.I*x**3*(x-1)/16),('y1_100',Vb(0,0,1,0,0,1),[t],5,2,(-1-s.I)/2),('y1_101',Vb(0,1,1,0,0,1),[t],4,4,8*s.I),('y1_010',Vb(1,0,0,0,0,1),[t],5,2,(-1+s.I)/2),('y1_011',Vb(1,1,0,0,0,1),[t],5,2,(-1+s.I)/2),('u1_01',Vb(0,1,0,0,1,0),[t],7,4,s.Rational(1,8)),('u1_11',Vb(0,1,1,0,1,0),[t],7,4,-s.Rational(1,8)),('zero_011',Vb(0,0,1,0,1,0),[t],7,2,s.I/16),('zero_001',Vb(0,0,0,0,1,0),[t],7,1,s.I/16),('zero_101',Vb(1,0,0,0,1,0),[t],7,4,s.I/8)];assert len(proof['families'])==13;identity_count=0;pf_counts={};bounds={};specs={
'w1_10':([(j,2)for j in[1,2,5,6]],['x+1','xi0+xi6','xi1','xi2','xi3','xi4','xi5'],[3,4],'x-1'),
'w1_00':([(j,2)for j in[3,5]],['xi3','xi2+xi6','xi0*xi6','xi4*xi6','(x+1)*xi6','(x-1)*xi1*xi4+xi0*xi5'],[1,2,4,6],'x*(x-1)'),
'u1_01':([(j,2)for j in[1,2,4,5]],['xi6','xi2','xi1+xi3','xi3^2+xi0*xi5'],[3,6],'1'),
'zero_011':([(j,2)for j in[2,4,5,6]],['xi6','xi4','xi2','xi3^2+xi1*xi5'],[1,3],'1'),
'zero_101':([(j,2)for j in[2,4,5]],['xi2','xi4*xi6','xi1^2+xi3^2-xi4*xi5+2*xi0*xi6'],[1,3,6],'1')}
for rec,(tail,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 name='N3_sf_bd_'+tail;assert rec['name']==name and all(s.expand(s.sympify(v)-e)==0 for v,e in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if tail in ['w1_01','y1_100','y1_010','y1_011','zero_001']:assert HH==[0]*6;print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 if tail in specs:
  nil,gs,js,D=specs[tail];rs=rec['spec'];assert rs['nil']==[list(e)for e in nil]and rs['g']==gs and rs['j']==js and rs['D']==D;ee=rs['powers'];assert len(ee)==len(gs)*len(js)and all(e in[1,2]for e in ee);targets=[H[j-1]**e for j,e in nil]+[(rr.from_expr(s.sympify(D.replace('^','**')))*rr.from_expr(s.sympify(g.replace('^','**')))*H[j-1])**e for (g,j),e in zip([(g,j)for g in gs for j in js],ee)]
 else:assert rec['spec']=={'simple':True};targets=[h*h for h in H]
 actual=[rr.zero for _ in targets]
 for j,k,e in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
 assert actual==targets;identity_count+=len(targets)
 def bound(label,sub,degree,expected):
  FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);vs=sorted(FF.free_symbols,key=str)or[s.Symbol('dummy')];field=GaussianField(vs);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v!=0]for j in range(11)];dims=hilbert(rels,field,degree)[0];assert dims==expected;bounds[label]=dims
 if tail=='u1_01':
  sub={vv[6]:0,vv[2]:0,vv[1]:-vv[3]};hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs];assert hh==[0,0,-4*vv[0]*vv[3]**2,0,0,-4*vv[0]*vv[3]*vv[5]];bound(tail,sub|{vv[0]:1,vv[5]:-vv[3]**2},3,[1,4,10,21])
 if tail=='zero_011':
  sub={vv[6]:0,vv[4]:0,vv[2]:0};hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs];assert hh==[-4*vv[1]*vv[3]*vv[5],0,4*vv[3]**2*vv[5],0,0,0];assert all(h.subs({vv[1]:0,vv[3]:0})==0 for h in hh);bound(tail,sub|{vv[1]:1,vv[5]:-vv[3]**2},3,[1,4,10,21])
 if tail=='zero_101':
  Q=vv[1]**2+vv[3]**2-vv[4]*vv[5]+2*vv[0]*vv[6];qa=Q.subs(vv[6],0);qb=Q.subs(vv[4],0);assert s.hessian(qa,[vv[1],vv[3],vv[4],vv[5]]).det()==-4;assert s.hessian(qb,[vv[0],vv[1],vv[3],vv[6]]).det()==-16
  # Rank-four quadrics are irreducible. Each indicated nonempty affine chart is dense.
  # Scaling all source coefficients multiplies F by the same nonzero scalar.
  lam=s.Symbol('lam');assert(F.subs(dict((z,lam*z)for z in vv),simultaneous=True)-lam*F).applyfunc(s.expand)==s.zeros(16,11)
  A={vv[2]:0,vv[6]:0,vv[4]:1,vv[5]:vv[1]**2+vv[3]**2};B={vv[2]:0,vv[4]:0,vv[0]:1,vv[6]:-(vv[1]**2+vv[3]**2)/2};assert s.expand(Q.subs(A,simultaneous=True))==0 and s.expand(Q.subs(B,simultaneous=True))==0;bound(tail+'_coneA',A,4,[1,4,10,20,42]);bound(tail+'_coneB',B,4,[1,4,10,20,42])
 if tail=='w1_00':
  sub={vv[6]:0,vv[3]:0,vv[2]:0};hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs];assert hh==[4*vv[0]*vv[1]*vv[4],-vv[0]*vv[4]*vv[5],0,0,0,4*vv[0]*vv[4]*vv[5]];bound(tail+'_open',sub|{vv[0]:1,vv[5]:-(x-1)*vv[1]*vv[4]},5,[1,4,10,20,35,58]);sub={x:-1,vv[0]:0,vv[4]:0,vv[3]:0,vv[2]:-vv[6]};hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs];assert hh==[0,0,0,4*vv[6]**3,0,0];bound(tail+'_closed',sub|{vv[2]:-1,vv[6]:1},3,[1,4,10,22])
 if tail=='w1_10':
  sub={x:-1,vv[1]:0,vv[2]:0,vv[3]:0,vv[4]:0,vv[5]:0,vv[0]:-vv[6]};hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs];assert hh==[0,0,4*vv[6]**3,4*vv[6]**3,0,0];bound(tail,sub|{vv[0]:-1,vv[6]:1},3,[1,4,10,22])
 print('FULL_KERNEL_PFAFFIANS_AND_BOUNDARIES_PASS',name,len(P),flush=True)
assert identity_count==98 and len(bounds)==7
# Complete graph action and all finite-two-support normalizations.
L,X,al,be,ga=s.symbols('L X al be ga');base=Vb(t,u,v,w,x,y);newpars=[t+u*L-X*v-X*w*L,u-X*w,v+w*L,w,x+y*L,y]
def equiv(source,target,sub,rows):
 ZZ=s.Matrix.hstack(*map(tensor_quad,target));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs(sub,simultaneous=True)))for e in source]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.cancel)==s.zeros(16,5);det=s.factor(TT.det());assert det!=0;return det
assert equiv(base,Vb(*newpars),{b:b+X*d,c:c+L*a},[1,3,6,11,15])==1
scaled=Vb(al**2*t/(be*ga),al*u/be,al**2*v/ga,al*w,al**2*x,al*ga*y);assert all(s.cancel(e.subs({a:al*a,b:be*b,c:ga*c},simultaneous=True)-fac*f)==0 for e,f,fac in zip(base,scaled,[al*be,al,be*ga,ga,1]))
assert [s.expand(e.subs({a:1,b:0,d:0},simultaneous=True))for e in base]==[0,0,t+u*c,v+w*c,x+y*c]
def tor(tt,uu,vv,ww,xx,yy,av,bv,gv):
 av,bv,gv=map(s.sympify,[av,bv,gv]);return list(map(s.cancel,[av**2*tt/(bv*gv),av*uu/bv,av**2*vv/gv,av*ww,av**2*xx,av*gv*yy]))
assert all(s.cancel(e.subs({X:u/w,L:-v/w},simultaneous=True)-f)==0 for e,f in zip(newpars,[t-u*v/w,0,0,w,x-v*y/w,y]));assert tor(t,0,0,w,x,y,1/w,1,1)==[t/w**2,0,0,1,x/w**2,y/w]
for tt,yy in [(t,y),(t,0),(0,y),(0,0)]:
 gv=1/yy if yy!=0 else s.S.One;bv=tt/gv if tt!=0 else s.S.One;assert tor(tt,0,0,1,x,yy,1,bv,gv)==[int(tt!=0),0,0,1,x,int(yy!=0)]
# For w=1,t=0 finite-two-support forces x!=0; x=1 in the y=0 cases is handled below.
assert all(s.cancel(e.subs({w:0,L:-x/y,X:(t-u*x/y)/v},simultaneous=True)-f)==0 for e,f in zip(newpars,[0,u,v,0,0,y]))
assert tor(0,0,v,0,0,1/(al**3*v),al,1,al**2*v)==[0,0,1,0,0,1]
assert tor(0,u,v,0,0,1/(al**3*v),al,al*u,al**2*v)==[0,1,1,0,0,1]
assert tor(t,0,0,0,0,y,1,t*y,1/y)==[1,0,0,0,0,1]
assert tor(t,al**2*y*t,0,0,0,y,al,al**3*y*t,1/(al*y))==[1,1,0,0,0,1]
# w=y=0,x!=0: if u!=0 kill t with L, otherwise if v!=0 kill t with X.
assert all(s.cancel(e.subs({w:0,y:0,L:-t/u,X:0},simultaneous=True)-f)==0 for e,f in zip(newpars,[0,u,v,0,x,0]))
assert all(s.cancel(e.subs({w:0,y:0,u:0,L:0,X:t/v},simultaneous=True)-f)==0 for e,f in zip(newpars,[0,0,v,0,x,0]))
assert tor(0,u,0,0,1/al**2,0,al,al*u,1)==[0,1,0,0,1,0]
assert tor(0,u,v,0,1/al**2,0,al,al*u,al**2*v)==[0,1,1,0,1,0]
assert tor(0,0,v,0,1/al**2,0,al,1,al**2*v)==[0,0,1,0,1,0]
assert tor(t,0,0,0,1/al**2,0,al,al**2*t,1)==[1,0,0,0,1,0]
assert tor(0,0,0,0,1/al**2,0,al,1,1)==[0,0,0,0,1,0]
# The algebraically closed base field supplies every nonzero square/cube root used above.
# x=1 boundary of w1,y0 is the already excluded ab square flag after a plane change.
assert equiv(Vb(t,0,0,1,1,0),[a*a,a*b,b*c+t*a*d/2,c*d+a*c,d*d],{a:(a+d)/2,d:(a-d)/2,b:c,c:b},[0,1,6,11,15])!=0
# w=y=x=0: new plane gives N3/ad square flag if v!=0,and a plane pencil if v=0.
sub={a:d,d:a,b:c-u*d,c:b};m=[s.expand(e.subs(sub,simultaneous=True))for e in Vb(t,u,v,0,0,0)];assert m==list(map(s.expand,[c*d-u*d*d,a*d,b*c+t*d*d,a*b+v*d*d,a*a]));Q=s.Matrix([[s.Poly(e.subs(a,0),b,c,d).coeff_monomial(mon)for e in m]for mon in[b*c,c*d,d*d]]);assert Q[:,[0,2,3]].det()==-v and Q[:2,[0,2]].det()==-1
for dep in ['scalar_quarter_two_point_plane_pencil_excluded','scalar_quarter_two_point_third_net_ad_square_flag_excluded','scalar_quarter_two_point_third_net_ab_square_flag_excluded']:
 assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly two support points,N3 plane restriction,U intersect aV=<ab,ad>.','conclusion':'Every graph coefficient and every boundary is excluded.','full_polynomial_kernel_count':13,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'hilbert_lower_bounds':bounds,'coverage':'All graph shears and scalings;thirteen universal kernels;98 identities;seven growth obstructions including two irreducible quadratic cones;all omitted kernel boundaries reduced to earlier square-flag or pencil exclusions.','limitations':['Finite exactly-two-point support is essential.','Independent audit and novelty search remain pending.','The other three square-free flags,plane restriction dimension four,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: transverse bd flag excluded')
