from pathlib import Path
src=Path('code/verify_scalar_quarter_two_point_third_net_transverse_coordinate_flag_complete.py').read_text();prefix=src[:src.index('from exact_gaussian_hilbert')].replace('finite two-point square-free flag <ac,ad>','finite two-point square-free flag <ab,ac>').replace('third_net_transverse_coordinate_flag_complete','third_net_transverse_bc_flag_excluded');common=src[src.index(' pfrec=rec[\'pf\']'):src.index(' targets=[h*h')]
body=r'''
def Vbc(tt,uu,vv,ww,xx,yy=0):return[a*b,a*c,b*c+tt*a*a+uu*a*d,c*d+vv*a*a+ww*a*d,d*d+xx*a*a+yy*a*d]
J=v*v+v+x;models=[('uw1_diff',Vbc(v+1,1,v,1,x),[v,x],4,8*J**3,-8*s.I*J),('uw1_J0_patch',Vbc(v+1,1,v,1,-v*(v+1)),[v],4,-4,8),('uw1_equal',Vbc(1,1,1,1,x),[x],4,4,8*s.I*(x+1)**3),('uw1_zero',Vbc(0,1,0,1,1),[t],4,4,8*s.I),('u0w1_11_x',Vbc(1,0,1,1,x),[x],4,1,-8*s.I),('u0w1_10_0',Vbc(1,0,0,1,0),[t],4,1,8),('u0w1_10_1',Vbc(1,0,0,1,1),[t],4,4,8*s.I),('u0w1_01_patch',Vbc(0,0,1,1,x),[x],5,2,-(x+1)**3),('u0w1_00_1',Vbc(0,0,0,1,1),[t],5,2,-1),('u1w0_11_x',Vbc(1,1,1,0,x),[x],4,8,-8*s.I),('u1w0_10_0',Vbc(0,1,1,0,0),[t],4,4,8*s.I),('u1w0_10_1',Vbc(0,1,1,0,1),[t],4,4,8*s.I),('u1w0_01_patch',Vbc(1,1,0,0,x),[x],5,-2,4*s.I*(x+1)**3),('u1w0_00_1',Vbc(0,1,0,0,1),[t],5,2,-4),('uw0_010',Vbc(0,0,1,0,0),[t],5,2,-1),('uw0_011',Vbc(0,0,1,0,1),[t],5,2,(1+s.I)/2),('uw0_100',Vbc(1,0,0,0,0),[t],5,2,4*s.I),('uw0_101',Vbc(1,0,0,0,1),[t],5,2,2+2*s.I),('uw0_110',Vbc(1,0,1,0,0),[t],4,4,8*s.I),('uw0_111',Vbc(1,0,1,0,1),[t],4,4,8*s.I)];assert len(proof['families'])==20;identity_count=0;pf_counts={};hzero=[]
for rec,(tail,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 name='N3_sf_bc_'+tail;assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
'''
end=r'''
 targets=[h*h for h in H];actual=[rr.zero for _ in targets]
 for j,k,e in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
 assert actual==targets;identity_count+=len(targets);print('FULL_KERNEL_AND_ALL_H_SQUARES_PASS',name,len(P),flush=True)
assert identity_count==72 and len(hzero)==8
# Full six-parameter graph, determinant-one shear, and exact torus weights.
L,al,be,ga=s.symbols('L al be ga');base=Vbc(t,u,v,w,x,y);moved=Vbc(t+u*L,u,v+w*L,w,x+y*L+L*L,y+2*L);rows=[1,2,6,11,15];ZZ=s.Matrix.hstack(*map(tensor_quad,moved));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs(d,d+L*a)))for e in base]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and TT.det()==1
newpars=[t+u*L,u,v+w*L,w,x+y*L+L*L,y+2*L];assert all(s.cancel(e.subs(L,-y/2)-f)==0 for e,f in zip(newpars,[t-u*y/2,u,v-w*y/2,w,x-y*y/4,0]))
scaled=Vbc(al**2*t/(be*ga),al*u/(be*ga),al**2*v/ga,al*w/ga,al**2*x,al*y);assert all(s.cancel(e.subs({a:al*a,b:be*b,c:ga*c},simultaneous=True)-fac*f)==0 for e,f,fac in zip(base,scaled,[al*be,al*ga,be*ga,ga,1]))
assert [s.expand(e.subs({a:1,b:0,c:0},simultaneous=True))for e in Vbc(t,u,v,w,x)]==[0,0,t+u*d,v+w*d,d*d+x]
def tor(tt,uu,vv,ww,xx,av,bv,gv):
 av,bv,gv=map(s.sympify,[av,bv,gv]);return list(map(s.cancel,[av**2*tt/(bv*gv),av*uu/(bv*gv),av**2*vv/gv,av*ww/gv,av**2*xx]))
def same(actual,expected):assert all(s.cancel(e-f)==0 for e,f in zip(actual,expected))
# u,w both nonzero: normalize them,then use residual weights(1,1,2).
same(tor(t,u,v,w,x,1,u/w,w),[t/u,1,v/w,1,x]);same(tor(t,1,v,1,x,al,1,al),[al*t,1,al*v,1,al**2*x]);same(tor(t,1,v,1,x,1/(t-v),1,1/(t-v)),[v/(t-v)+1,1,v/(t-v),1,x/(t-v)**2]);assert s.cancel(x/(t-v)**2+v/(t-v)*(v/(t-v)+1)-(x+t*v)/(t-v)**2)==0
same(tor(t,1,t,1,x,1/t,1,1/t),[1,1,1,1,x/t**2]);same(tor(0,1,0,1,1/al**2,al,1,al),[0,1,0,1,1])
# If t=v,common-root exclusion is exactly x+t²!=0;otherwise there is no common root.
assert s.expand((d*d+x).subs(d,-t))==x+t*t
# u=0,w!=0: five exhaustive families.
same(tor(t,0,v,w,x,1,1,w),[t/w,0,v/w,1,x]);same(tor(t,0,v,1,x,1/v,t/v,1/v),[1,0,1,1,x/v**2])
same(tor(t,0,0,1,1/al**2,al,al*t,al),[1,0,0,1,1]);same(tor(t,0,0,1,0,1,t,1),[1,0,0,1,0]);same(tor(0,0,v,1,x,1/v,1,1/v),[0,0,1,1,x/v**2]);same(tor(0,0,0,1,1/al**2,al,1,al),[0,0,0,1,1])
# w=0,u!=0: the other five exhaustive families.
same(tor(t,u,v,0,x,1,u,1),[t/u,1,v,0,x]);same(tor(t,1,v,0,x,1/t,t/v,v/t**2),[1,1,1,0,x/t**2])
same(tor(0,1,v,0,1/al**2,al,1/(al*v),al**2*v),[0,1,1,0,1]);same(tor(0,1,v,0,0,1,1/v,v),[0,1,1,0,0]);same(tor(t,1,0,0,x,1/t,1/t,1),[1,1,0,0,x/t**2]);same(tor(0,1,0,0,1/al**2,al,al,1),[0,1,0,0,1])
# The x=-1 exclusions in the normalized t=0 or v=0 families are precisely extra points.
for tt,uu,vv,ww in [(0,0,1,1),(1,1,0,0),(1,1,1,1)]:assert [s.expand(e.subs({a:1,b:0,c:0,d:-1},simultaneous=True))for e in Vbc(tt,uu,vv,ww,-1)]==[0]*5
# u=w=0: independently normalize all three coefficients; t=v=0 has an extra root.
for tt,vv,xx in __import__('itertools').product([0,t],[0,v],[0,1/al**2]):
 if tt==vv==0:continue
 gv=al**2*vv if vv!=0 else s.S.One;bv=al**2*tt/gv if tt!=0 else s.S.One;same(tor(tt,0,vv,0,xx,al,bv,gv),[int(tt!=0),0,int(vv!=0),0,int(xx!=0)])
# Algebraic closedness supplies the nonzero roots above,including d²+x=0 in the omitted case.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly two support points,N3 plane restriction,U intersect aV=<ab,ac>.','conclusion':'All six graph coefficients and all boundary cases are excluded.','full_polynomial_kernel_count':20,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'H_identically_zero_family_count':len(hzero),'coverage':'Exact six-parameter shear and torus action;twenty complete kernels;eight H-zero families;twelve all-H-square polynomial certificates;all exceptional roots and finite-two-support exclusions.','limitations':['Finite exactly-two-point support is essential.','Independent audit and novelty search remain pending.','The two mixed square-free flags,plane restriction dimension four,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: transverse bc flag excluded')
'''
Path('code/verify_scalar_quarter_two_point_third_net_transverse_bc_flag_excluded.py').write_text(prefix+body+common+end)
