from pathlib import Path
src=Path('code/verify_scalar_quarter_two_point_third_net_mixed_bcd_flag_excluded.py').read_text()
head=src.split('AA=t-v+x;')[0].replace('mixed_bcd_flag_excluded','mixed_bcdiff_flag_excluded').replace('<ab,a(c-d)>','<a(b-c),ad>')
head=head.replace('return[a*b,a*(c-d),b*c+tt*a*a+uu*a*d,c*d+vv*a*a+ww*a*d,d*d+xx*a*a+yy*a*d]','return[a*(b-c),a*d,b*c+tt*a*a+uu*a*b,c*d+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]')
models='''JJ=t+x*x-x
models=[
 ('w1y1',Vbc(t,0,0,1,x,1),[t,x],4,-2*x*x*JJ**3,4*s.I*x*x*JJ),
 ('w1y1_x0',Vbc(t,0,0,1,0,1),[t],4,2,4*s.I*t**3),
 ('w1y1_J0',Vbc(x-x*x,0,0,1,x,1),[x],4,-4,8*s.I*x**3),
 ('w1y0t1',Vbc(1,0,0,1,x,0),[x],4,x*x*(x-1)**2,4*s.I*x**3*(x-1)),
 ('w1y0t1_x0',Vbc(1,0,0,1,0,0),[t],5,1,2-2*s.I),
 ('w1y0t1_x1',Vbc(1,0,0,1,1,0),[t],4,1,8),
 ('w1y0t0',Vbc(0,0,0,1,x,0),[x],4,x-1,4*s.I*x**3*(x-1)),
 ('w1y0t0_x1',Vbc(0,0,0,1,1,0),[t],4,1,8),
 ('w0y1v1',Vbc(0,u,1,0,0,1),[u],4,-4,-8*s.I),
 ('w0y1v0',Vbc(1,u,0,0,0,1),[u],5,1,(1-s.I)/4),
 ('w0y0v1x0',Vbc(0,0,1,0,0,0),[t],5,9,-6-6*s.I),
 ('w0y0v1x1',Vbc(0,0,1,0,1,0),[t],4,2,4*s.I),
 ('w0y0v0t0',Vbc(0,0,0,0,1,0),[t],5,1,(1-s.I)/4),
 ('w0y0v0t1',Vbc(1,0,0,0,1,0),[t],5,1,(1-s.I)/4)
];assert len(proof['families'])==14;identity_count=0;pf_counts={};hzero=[]
'''
body='for rec,'+src.split('for rec,',1)[1].split('# Exact full graph transformations')[0]
body=body.replace("name='N3_sf_bcd_'","name='N3_sf_bcdiff_'").replace('identity_count==60 and len(hzero)==9','identity_count==54 and len(hzero)==5')
tail='''# Exact six-parameter graph, two-parameter shear and torus.
L,X,al,be=s.symbols('L X al be');base=Vbc(t,u,v,w,x,y);rows=[1,3,6,11,15]
newpars=[t+u*L+L*L-X*(v+w*L),u+2*L-X*w,v+w*L,w,x+y*L,y];moved=Vbc(*newpars);ZZ=s.Matrix.hstack(*map(tensor_quad,moved));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs({b:b+X*d+L*a,c:c+L*a},simultaneous=True)))for e in base]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and TT.det()==1
scaled=Vbc(al**2*t/be**2,al*u/be,al**2*v/be,al*w,al**2*x,al*be*y);assert all(s.cancel(e.subs({a:al*a,b:be*b,c:be*c},simultaneous=True)-fac*f)==0 for e,f,fac in zip(base,scaled,[al*be,al,be**2,be,1]))
assert [s.expand(e.subs({a:1,c:b,d:0},simultaneous=True))for e in base]==[0,0,b*b+t+u*b,v+w*b,x+y*b]
def tor(tt,uu,vv,ww,xx,yy,av,bv):
 av,bv=map(s.sympify,[av,bv]);return list(map(s.cancel,[av**2*tt/bv**2,av*uu/bv,av**2*vv/bv,av*ww,av**2*xx,av*bv*yy]))
def same(actual,expected):assert all(s.cancel(e-f)==0 for e,f in zip(actual,expected))
# w!=0: first kill u,v, then set w=1.
same([e.subs({L:-v/w,X:(u-2*v/w)/w},simultaneous=True)for e in newpars],[t-u*v/w+v*v/w**2,0,0,w,x-y*v/w,y])
same(tor(t,0,0,w,x,y,1/w,1),[t/w**2,0,0,1,x/w**2,y/w])
same(tor(t,0,0,1,x,y,1,1/y),[t*y*y,0,0,1,x,1])
same(tor(be**2,0,0,1,x,0,1,be),[1,0,0,1,x,0])
assert [e.subs({a:1,b:0,c:0,d:0},simultaneous=True)for e in Vbc(0,0,0,1,0,y)]==[0]*5
# w=0,y!=0: set x=0, then v!=0 permits killing t.
same([e.subs({w:0,L:-x/y,X:0},simultaneous=True)for e in newpars],[t-u*x/y+x*x/y**2,u-2*x/y,v,0,0,y])
same([e.subs({w:0,x:0,L:0,X:t/v},simultaneous=True)for e in newpars],[0,u,v,0,0,y])
same(tor(0,u,v,0,0,1/(al**3*v),al,al**2*v),[0,u/(al*v),1,0,0,1])
# v=0 forces t!=0 after x=0; a nonzero fourth root sets t=y=1.
same(tor(1/(al**4*y*y),u,0,0,0,y,al,1/(al*y)),[1,al**2*y*u,0,0,0,1])
assert [e.subs({a:1,b:0,c:0,d:0},simultaneous=True)for e in Vbc(0,u,0,0,0,y)]==[0]*5
# w=y=0,v!=0: kill t,u and normalize v and each nonzero x.
same([e.subs({w:0,y:0,L:-u/2,X:(t-u*u/4)/v},simultaneous=True)for e in newpars],[0,0,v,0,x,0])
same(tor(0,0,v,0,1/al**2,0,al,al**2*v),[0,0,1,0,1,0]);same(tor(0,0,v,0,0,0,1,v),[0,0,1,0,0,0])
# w=y=v=0: kill u; x=0 gives an extra root of b²+t, so x!=0.
same([e.subs({w:0,y:0,v:0,L:-u/2,X:0},simultaneous=True)for e in newpars],[t-u*u/4,0,0,0,x,0])
same(tor(be**2/al**2,0,0,0,1/al**2,0,al,be),[1,0,0,0,1,0]);same(tor(0,0,0,0,1/al**2,0,al,1),[0,0,0,0,1,0])
# All second,third and fourth roots used above exist and are nonzero.
# w=y=1: the only extra-point condition is t=x=0; J=0 gives t=x-x².
assert s.expand(JJ.subs(t,x-x*x))==0
# Thus the generic chart xJ!=0 and the two boundary charts x=0,t!=0 and J=0,x!=0 cover all allowed values.
# w=1,y=0,t=0 needs x!=0; t=1 allows all x, including separate 0 and 1 kernels.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly two support points,N3 plane restriction,U intersect aV=<a(b-c),ad>.','conclusion':'All graph coefficients and all boundary cases are excluded.','full_polynomial_kernel_count':14,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'H_identically_zero_family_count':len(hzero),'coverage':'Full two-parameter shear and torus;all nine normalized families and every exceptional determinant locus;fourteen complete kernels;54 polynomial H-square identities.','limitations':['Finite exactly-two-point support is essential.','Independent audit and novelty search remain pending.','Plane restriction dimension four and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: mixed bcdiff flag excluded')
'''
Path('code/verify_scalar_quarter_two_point_third_net_mixed_bcdiff_flag_excluded.py').write_text(head+models+body+tail)
