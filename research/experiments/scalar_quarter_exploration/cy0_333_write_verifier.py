from pathlib import Path
src=Path('code/verify_scalar_quarter_two_point_third_net_ab_square_flag_excluded.py').read_text();prefix=src[:src.index('from exact_multivariate_hilbert')].replace('square flag <a²,ab>','square flag <a²,ad>').replace('third_net_ab_square_flag','third_net_ad_square_flag');common=src[src.index(' pfrec=rec[\'pf\']'):src.index(' targets=[h*h')]
body=r'''
p0,q0,s0=s.symbols('p0 q0 s0')
def Gd(pp,qq,ss):return[a*a,a*d,b*c,c*d+pp*a*b,d*d+qq*a*b+ss*a*c]
bits=['000','001','010','011','100','101','110','111'];nlist=[10,7,10,7,7,5,7,5];klist=[1,128,60466176,279936,128,32,279936,7776];mlist=[(1+s.I)/16,(1+s.I)/2,3*(1+s.I)/128,-3*(1+s.I)/8,-8,8-8*s.I,3*s.I,12+12*s.I];assert len(proof['families'])==8;identity_count=0;pf_counts={};aa=s.zeros(16,1);aa[0]=1;dd=s.zeros(16,1);dd[15]=1
for rec,bit,n,kdet,mdet in zip(proof['families'],bits,nlist,klist,mlist):
 name='N3_d_'+bit;U=Gd(*map(int,bit));pars=[t];assert rec['name']==name and all(s.expand(s.sympify(v)-e)==0 for v,e in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if bit in ['100','101','111']:assert HH==[0]*6;print('ALL_H_ZERO_PASS',name,flush=True);continue
'''
end=r'''
 def liftcheck(label,targets,generators=None):
  global identity_count
  if generators is None:generators=P
  actual=[rr.zero for _ in targets]
  for j,k,e in rec[label]:assert 0<=j<len(generators)and 0<=k<len(targets);actual[k]+=generators[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets)
 def veq(v,e):assert(v-e).applyfunc(s.expand)==s.zeros(16,1)
 if bit=='001':liftcheck('d001',[h**e for h,e in zip(H,[2,2,2,2,1,3])])
 if bit=='011':liftcheck('d011',[h*h for h in H])
 if bit=='010':
  liftcheck('d010',[H[j]**e for j,e in[(0,2),(2,2),(3,2),(4,2),(5,4)]]+[(rr.from_expr(vv[j])*H[1])**2 for j in[9,8,6,5,3]])
  sub={vv[j]:0 for j in[9,8,6,5,3]};assert s.expand(hs[1].subs(sub,simultaneous=True)+2*vv[2]**2*(2*vv[2]+vv[7]))==0;veq(F[:,2].subs(sub,simultaneous=True),-2*vv[2]*aa)
 if bit=='110':
  liftcheck('d110',[rr.from_expr(vv[5])**4]);sub={vv[5]:0};hh=[s.expand(v.subs(sub,simultaneous=True))for v in hs];assert any(hh)and all(s.expand(h.subs(vv[2],0))==0 for h in hh);veq(F[:,2].subs(sub,simultaneous=True),-2*vv[2]*aa)
 if bit=='000':
  gg=[vv[6],vv[8]*vv[9],vv[8]*vv[5],vv[8]*vv[2]];liftcheck('d000_global',[(rr.from_expr(g)*h)**2 for g in gg for h in H]);sub={vv[6]:0,vv[9]:0,vv[5]:0,vv[2]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);cd=s.zeros(16,1);cd[11]=1;dc=s.zeros(16,1);dc[14]=1;veq(FF[:,2],vv[8]*((-2+2*s.I)*cd+(-2-2*s.I)*dc));veq(FF[:,8],vv[8]*((-1-s.I)*cd+(-1+s.I)*dc));assert s.expand(FF[[11,14],[2,8]].det()+8*s.I*vv[8]**2)==0
  gg=[vv[0]*vv[5],vv[0]*(vv[2]+vv[7]),vv[5]*(vv[2]+2*vv[7])];liftcheck('d000_closed',[(rr.from_expr(g)*h)**2 for g in gg for h in H],P+[rr.from_expr(vv[6]),rr.from_expr(vv[8])]);sub={vv[6]:0,vv[8]:0};assert all(s.expand(h.subs(sub|{vv[0]:0,vv[5]:0},simultaneous=True))==0 for h in hs)
  for label,extra,expected in [('B',{vv[5]:0,vv[2]:-vv[7]},[0,0,-vv[0]*vv[7]*vv[9],0,-vv[0]*vv[9]**2,0]),('C',{vv[0]:0,vv[2]:-2*vv[7]},[0,vv[5]**2*vv[9],-vv[1]*vv[5]*vv[9],0,0,-2*vv[5]*vv[7]*vv[9]])]:
   hh=[s.expand(v.subs(sub|extra,simultaneous=True))for v in hs];assert all(s.expand(v-e)==0 for v,e in zip(hh,expected));veq(F[:,2].subs(sub|extra,simultaneous=True),2*vv[9]*dd)
 print('FULL_KERNEL_PFAFFIANS_BOUNDARY_PASS',name,len(P),flush=True)
assert identity_count==65
# All six graph coefficients, with determinant-one generator and basis changes.
P,Q,R,S,T,Uc,al,be,ga=s.symbols('P Q R S T Uc al be ga');base=[a*a,a*d,b*c+P*a*b+Q*a*c,c*d+R*a*b+S*a*c,d*d+T*a*b+Uc*a*c];target=Gd(R,T,Uc);sub={c:c-P*a,b:b-Q*a,d:d-S*a};rows=[0,3,6,11,15];ZZ=s.Matrix.hstack(*map(tensor_quad,target));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(sub,simultaneous=True)))for v in base]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(TT.det())==1
base=Gd(p0,q0,s0);scaled=Gd(al*be*p0/ga,al*be*q0,al*ga*s0);assert all(s.cancel(v.subs({a:al*a,b:be*b,c:ga*c},simultaneous=True)-fac*e)==0 for v,e,fac in zip(base,scaled,[al*al,al,be*ga,ga,1]))
for pp,qq,ss in __import__('itertools').product([0,p0],[0,q0],[0,s0]):
 pv=pp if pp!=0 else s.S.One;qv=qq if qq!=0 else s.S.One;sv=ss if ss!=0 else s.S.One;av=qv/(pv*sv);bv=pv*sv/qv**2;gv=pv/qv;assert all(v!=0 for v in[av,bv,gv]);out=[s.cancel(av*bv*pp/gv),s.cancel(av*bv*qq),s.cancel(av*gv*ss)];assert out==[int(pp!=0),int(qq!=0),int(ss!=0)]
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,N3=<bc,cd,d²>,square flag U intersect aV=<a²,ad>.','conclusion':'All graph coefficients and all eight boundary models are excluded.','full_polynomial_kernel_count':8,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'coverage':'Three H-zero kernels;all-H powers for two models;all other candidates excluded by actual squares or cd/dc two-cycles;complete graph normalizations.','limitations':['Independent audit and novelty search remain pending.','Combining all five square-flag orbits still requires the plane stabilizer proof.','All N3 square-free flags and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: ad square flag excluded')
'''
Path('code/verify_scalar_quarter_two_point_third_net_ad_square_flag_excluded.py').write_text(prefix+body+common+end)
