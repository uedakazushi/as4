from pathlib import Path
old=Path('code/verify_scalar_quarter_two_point_second_net_complete.py').read_text();head=old[:old.index('models=[')];head=head.replace('Complete N2:23 full kernels,20 Pfaffian identities,and a two-cycle obstruction.','N3 mixed square flag: five full kernels, fourteen identities, actual squares.').replace("SLUG='scalar_quarter_two_point_second_net_complete'","SLUG='scalar_quarter_two_point_third_net_mixed_square_flag_excluded'")
body=r'''
p0,u0=s.symbols('p0 u0')
def U(p,ss,uu):return[a*a,a*(b+c),b*c+p*a*d,c*d+ss*a*c,d*d+uu*a*c]
models=[('N3_square_bc',U(p0,1,u0),[p0,u0],16,-16),('N3_bc_s0_00',U(0,0,0),[t],1,16*s.I),('N3_bc_s0_01',U(0,0,1),[t],16,-16),('N3_bc_s0_10',U(1,0,0),[t],1,16*s.I),('N3_bc_s0_11',U(1,0,1),[t],16,-16)]
assert len(proof['families'])==5;identity_count=0
for rec,(name,UU,pars,kdet,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],UU));Z=s.Matrix.hstack(*map(tensor_quad,UU),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(4,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,4);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,4)
 z=s.symbols('z:4');T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C=(phase*T*phase).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 pfrec=rec['pf'];vv=s.symbols('xi:4');Tr=s.Matrix(pfrec['variable_transform']).applyfunc(s.sympify);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;Cr=C.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert Cr==s.Matrix(pfrec['Cr']).applyfunc(s.expand);polyvars=([p0,u0]if name=='N3_square_bc'else[])+list(vv);rr,*_=ring(polyvars,s.QQ);CC=[[rr.from_expr(e)for e in row]for row in Cr.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];radp=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[sum((radp[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(e))for e in pfrec['pfaffians']] and HH==[rr.from_expr(s.sympify(e))for e in pfrec['H']]
 def liftcheck(gens,targets,entries):
  actual=[rr.zero for _ in targets]
  for j,k,expr in entries:assert 0<=j<len(gens)and 0<=k<len(targets);actual[k]+=gens[j]*rr.from_expr(s.sympify(expr.replace('^','**')))
  assert actual==targets
 F=(Z*phaseinv*Cr).applyfunc(s.expand);aa=s.zeros(16,1);aa[0]=1;hs=[e.as_expr()for e in HH]
 if name=='N3_square_bc':
  ell=p0*vv[2]+vv[0]-vv[1];liftcheck(P,[HH[4]**2,rr.from_expr(p0*ell*vv[2]**3)],rec['witness']);liftcheck(P+[rr.from_expr(vv[3])],[rr.from_expr(u0*ell*vv[1]**3)],rec['conditional_witness']);identity_count+=3
  expected=[-vv[3]*ell*(3*p0*u0*vv[2]-u0*vv[1]+vv[3]),-vv[2]*(p0*vv[2]-vv[1])*ell,ell*(9*p0*p0*u0*vv[2]**2-6*p0*u0*vv[1]*vv[2]+4*p0*vv[2]*vv[3]+u0*vv[1]**2-2*vv[1]*vv[3]),vv[2]*vv[3]*ell,-vv[3]**2*ell,vv[2]*(3*p0*vv[2]-vv[1])*ell];assert all(s.expand(e-f)==0 for e,f in zip(hs,expected))
  # On H!=0, ell!=0. The identities give xi3=0,p*xi2=0,u*xi1=0.
  red=s.groebner([vv[3],p0*vv[2],u0*vv[1]],*polyvars);target=[0,vv[1]*vv[2]*ell,0,0,0,-vv[1]*vv[2]*ell];assert all(red.reduce(s.expand(e-f))[1]==0 for e,f in zip(hs,target))
  # Hence xi1,xi2!=0, so p=u=0. The displayed column is an actual square.
  assert(F[:,1].subs({p0:0,u0:0,vv[3]:0})+2*(vv[0]-vv[1])*aa).applyfunc(s.expand)==s.zeros(16,1)
 elif name in ['N3_bc_s0_01','N3_bc_s0_11']:
  ids=[0,2,3,4,5]if name.endswith('01')else list(range(6));assert all(HH[j]==0 for j in range(6)if j not in ids);liftcheck(P,[HH[j]**2 for j in ids],rec['witness']);identity_count+=len(ids)
 else:
  assert all(s.expand(e.subs(vv[0],0))==0 for e in hs);assert(F[:,1]+2*vv[0]*aa).applyfunc(s.expand)==s.zeros(16,1)
 print('FULL_KERNEL_PFAFFIANS_OBSTRUCTION_PASS',name,len(P),flush=True)
assert identity_count==14
# All graph coefficients and the exact flag-preserving transformations.
P,V,S,T,Uc,Zc,al,be=s.symbols('P V S T Uc Zc al be');base=[a*a,a*(b+c),b*c+P*a*c+V*a*d,c*d+S*a*c+T*a*d,d*d+Uc*a*c+Zc*a*d];target=U(V,S-Zc/2,Uc);sub={b:b-(P+T)*a,c:c-T*a,d:d-Zc*a/2};ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs(sub,simultaneous=True)))for e in base]);ZS=s.Matrix.hstack(*map(tensor_quad,target));rows=[0,1,6,11,15];change=(ZS[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZS*change-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(change.det())==1
ss=s.symbols('ss');base=U(p0,ss,u0);scaled=U(al*p0/be**2,al*ss,al*be*u0);assert all(s.cancel(e.subs({a:al*a,b:be*b,c:be*c},simultaneous=True)-fac*f)==0 for e,f,fac in zip(base,scaled,[al**2,al*be,be**2,be,1]))
# s!=0 may be normalized to1. On s=0 the two nonzero coefficients have independent weights.
assert s.Matrix([[1,-2],[1,1]]).det()==3;assert s.cancel((al*p0/be**2).subs(al,1/(be*u0))-p0/(be**3*u0))==0;assert s.cancel((al*be*u0).subs(al,1/(be*u0))-1)==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite two-point support,N3=<bc,cd,d²>,square-containing mixed flag <a²,a(b+c)>.','conclusion':'Every graph coefficient and every rank-jump boundary in this flag is excluded.','full_polynomial_kernel_count':5,'pfaffian_identity_count':14,'structural_obstruction':'Necessary nonzero H forces a nonzero a² column in the full relation space.','coverage':'s!=0 normalized to1 with arbitrary p,u; s=0 reduced to four coefficient patterns, all included.','limitations':['Independent audit and novelty search remain pending.','Other N3 square flags and square-free flags remain open; full classification is incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: N3 mixed square flag excluded, fourteen exact identities')
'''
Path('code/verify_scalar_quarter_two_point_third_net_mixed_square_flag_excluded.py').write_text(head+body)
