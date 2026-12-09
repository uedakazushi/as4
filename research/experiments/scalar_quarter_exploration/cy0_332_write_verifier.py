from pathlib import Path
src=Path('code/verify_scalar_quarter_two_point_third_net_mixed_cd_square_flag_excluded.py').read_text();prefix=src[:src.index('from exact_multivariate_hilbert')].replace('Exclude the N3 square flag <a²,a(c+d)>','Exclude the N3 square flag <a²,ab>').replace('scalar_quarter_two_point_third_net_mixed_cd_square_flag_excluded','scalar_quarter_two_point_third_net_ab_square_flag_excluded');common=src[src.index(' pfrec=rec[\'pf\']'):src.index(' targets=[h*h')]
body=r'''
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
p0,s0,u0=s.symbols('p0 s0 u0')
def Gb(pp,ss,uu):return[a*a,a*b,b*c+pp*a*d,c*d+ss*a*c,d*d+uu*a*c]
bits=['000','001','010','011','100','101','110','111'];nlist=[7,5,7,5,7,4,7,4];klist=[128,32,128,32,128,16,128,16];mlist=[s.I/2,2+2*s.I,-s.Rational(1,2),2-2*s.I,s.I/2,16,-s.Rational(1,2),16];gs={'000':['xi4','xi2*xi3','xi2*xi5','xi2*xi6','xi3*xi6','xi5*xi6'],'010':['xi1','xi2','xi3','xi6'],'100':['xi3','xi4','xi5','xi2*xi6']};assert len(proof['families'])==8;identity_count=0;pf_counts={};hilbert_reports={};aa=s.zeros(16,1);aa[0]=1;dd=s.zeros(16,1);dd[15]=1
for rec,bit,n,kdet,mdet in zip(proof['families'],bits,nlist,klist,mlist):
 name='N3_b_'+bit;U=Gb(*map(int,bit));pars=[t];assert rec['name']==name and all(s.expand(s.sympify(v)-e)==0 for v,e in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if bit in ['001','011']:assert HH==[0]*6;print('ALL_H_ZERO_PASS',name,flush=True);continue
 if bit in ['101','111']:
  assert HH==[128*z[2]*z[3]**2,0,-64*z[3]**3,0,0,0];F=(Z*phaseinv*C0).applyfunc(s.expand);assert(F[:,4]-4*z[3]*aa).applyfunc(s.expand)==s.zeros(16,1);print('ACTUAL_SQUARE_PASS',name,flush=True);continue
'''
end=r'''
 targets=[h*h for h in H]if bit=='110'else[(rr.from_expr(s.sympify(g))*h)**2 for g in gs[bit]for h in H];actual=[rr.zero for _ in targets]
 for j,k,e in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
 assert actual==targets;identity_count+=len(targets)
 def veq(v,e):assert(v-e).applyfunc(s.expand)==s.zeros(16,1)
 if bit=='000':
  sub={vv[4]:0,vv[3]:0,vv[5]:0,vv[6]:0};veq(F[:,2].subs(sub,simultaneous=True),-2*vv[2]*aa)
  sub={vv[4]:0,vv[2]:0,vv[3]:0,vv[5]:0};veq(F[:,2].subs(sub,simultaneous=True),2*vv[6]*dd)
  sub={vv[4]:0,vv[2]:0,vv[6]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);vs=[vv[0],vv[1],vv[3],vv[5]];assert not(FF.free_symbols-set(vs));field=GaussianField(vs);relations=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v!=0]for j in range(11)];dims,rep=hilbert(relations,field,4);assert dims==[1,4,10,20,36];hilbert_reports['B000_closed']=dims
 if bit=='010':
  sub={vv[1]:0,vv[2]:0,vv[3]:0,vv[6]:0};hh=[s.expand(v.subs(sub,simultaneous=True))for v in hs];assert hh==[0,8*vv[0]*vv[4]*vv[5],0,0,0,-vv[0]*vv[4]*vv[5]];veq(F[:,1].subs(sub,simultaneous=True),-2*vv[0]*aa)
 if bit=='100':
  sub={vv[3]:0,vv[4]:0,vv[5]:0};hh=[s.expand(v.subs(sub,simultaneous=True))for v in hs];assert hh==[0,-vv[1]*vv[2]**2,0,0,-vv[0]*vv[6]**2,0];veq(F[:,2].subs(sub|{vv[6]:0},simultaneous=True),-2*vv[2]*aa);veq(F[:,2].subs(sub|{vv[2]:0},simultaneous=True),2*vv[6]*dd)
 print('FULL_KERNEL_PFAFFIANS_BOUNDARY_PASS',name,len(P),flush=True)
assert identity_count==90
# Full graph normalization: no hypotheses on any graph coefficient.
P,V,S,T,Uc,Zc,al,be,ga=s.symbols('P V S T Uc Zc al be ga');base=[a*a,a*b,b*c+P*a*c+V*a*d,c*d+S*a*c+T*a*d,d*d+Uc*a*c+Zc*a*d];target=Gb(V,S-Zc/2,Uc);sub={b:b-P*a,c:c-T*a,d:d-Zc*a/2};rows=[0,1,6,11,15];ZZ=s.Matrix.hstack(*map(tensor_quad,target));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(sub,simultaneous=True)))for v in base]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(TT.det())==1
base=Gb(p0,s0,u0);scaled=Gb(al*p0/(be*ga),al*s0,al*ga*u0);assert all(s.cancel(v.subs({a:al*a,b:be*b,c:ga*c},simultaneous=True)-fac*e)==0 for v,e,fac in zip(base,scaled,[al*al,al*be,be*ga,ga,1]))
# Each of the three zero/nonzero choices is separately normalized, with all scales nonzero.
for pp,ss,uu in __import__('itertools').product([0,p0],[0,s0],[0,u0]):
 av=1/ss if ss!=0 else s.S.One;gv=1/(av*uu)if uu!=0 else s.S.One;bv=av*pp/gv if pp!=0 else s.S.One;assert av!=0 and gv!=0 and bv!=0;out=[s.cancel(av*pp/(bv*gv)),s.cancel(av*ss),s.cancel(av*gv*uu)];assert out==[int(pp!=0),int(ss!=0),int(uu!=0)]
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,N3=<bc,cd,d²>,square flag U intersect aV=<a²,ab>.','conclusion':'All graph coefficients and all eight boundary models are excluded.','full_polynomial_kernel_count':8,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'hilbert_lower_bounds':hilbert_reports,'coverage':'Two H-zero kernels;two direct actual squares;ninety identities reducing remaining four models to actual squares or a full four-parameter family with all-fiber A4>=36.','limitations':['Independent audit and novelty search remain pending.','The N3 d square flag,all square-free flags,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: ab square flag excluded')
'''
Path('code/verify_scalar_quarter_two_point_third_net_ab_square_flag_excluded.py').write_text(prefix+body+common+end)
