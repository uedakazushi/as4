from pathlib import Path
s=Path('work/4051_t_one_exact_setup.py').read_text();aa=s.index('begin=time.monotonic()');bb=s.index('D=json.load');s=s[:aa]+"""begin=time.monotonic();branch=int(sys.argv[1])if len(sys.argv)>1 else 0;nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,2)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
F=NativeQuadraticFunctionField(H,5)
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
alpha=lf(H.generator);beta=F.generator;im=lf(lh(B(sp.I)));t=alpha*(beta+im)/2;delta=alpha*(1+im*beta)/2
k=alpha*(beta-5*im)/10 if branch==0 else alpha*(2*im-beta)/2;e=delta*beta/5 if branch==0 else delta*alpha;nn=(-t+delta)/2;s=(e-t)/2;f=F.one;r=k-2*e;zero=F.zero;one=F.one
assert not((t*t-7)*k*k+t*(2*t*t-5)*k+t**4-7*t*t+9)
assert not(3*e*e-((t*t-6)+2*t*k-2*k*k))
V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
"""+s[bb:];aa=s.index('prime=1009;');bb=s.index('def matnull');s=s[:aa]+"""nm=0
for candidate_prime in sp.primerange(1009,5000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(2,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)
 if imroots and dmroots and emroots:break
assert emroots and dmroots;imod=int(imroots[0]);dm=int(dmroots[0]);em=int(emroots[0])
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sample(c):return(sh(c.a)+em*sh(c.b))%prime
print('EXACT_POINT_CHART_EXCEPTION_R_READY',branch,time.monotonic()-begin,flush=True)
"""+s[bb:];s=s.replace('lf(nn)','nn').replace('lf(1/nn)','1/nn');s=s.replace('rr=next(row for row in constraints if row[3]);rho=-rr[0]/rr[3];assert all(not(row[0]+row[3]*rho)for row in constraints)','rr=next(row for row in constraints if row[0]);rho=-rr[3]/rr[0];assert all(not(row[0]*rho+row[3])for row in constraints)');Path('work/4098_point_exception_exact_setup.py').write_text(s)
s=Path('work/4051_t_one_auxiliary_quadratic.py').read_text().replace('work/4051_t_one_exact_setup.py','work/4098_point_exception_exact_setup.py').replace('point=[{zero_m:one},{(1,0):one},{(0,1):one},{zero_m:rho}]','point=[{zero_m:rho},{(1,0):one},{(0,1):one},{zero_m:one}]').replace('psi0=[Q.one,lq(ell0)+lq(ell1)*qq,qq,lq(rho)]','psi0=[lq(rho),lq(ell0)+lq(ell1)*qq,qq,Q.one]').replace("'work/4051_t_one_auxiliary_quadratic.json'","'work/4098_branch'+str(branch)+'_point_quadratic.json'");Path('work/4098_point_exception_auxiliary_quadratic.py').write_text(s)
s=Path('work/4051_t_one_exact_filtration.py').read_text();aa=s.index('for candidate_prime');bb=s.index('def sampleQ');s=s[:aa]+"""for candidate_prime in sp.primerange(1009,5000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(2,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)
 if not(imroots and dmroots and emroots):continue
 imod=int(imroots[0]);dm=int(dmroots[0]);em=int(emroots[0]);qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
 if qroots:break
assert qroots;qm=int(qroots[0]);sampleF=sample
"""+s[bb:];s=s.replace('work/4051_t_one_auxiliary_quadratic.py','work/4098_point_exception_auxiliary_quadratic.py').replace('RQ=[[lq(c)for c in row]for row in R]','normal=psi0[0]+psi0[3];assert normal.norm();psi0=[c/normal for c in psi0]\nRQ=[[lq(c)for c in row]for row in R]').replace('assert out[0].norm();out=[c/out[0]for c in out]','normal=out[0]+out[3];assert normal.norm();out=[c/normal for c in out]').replace("'work/4051_t_one_exact_filtration.json'","'work/4098_branch'+str(branch)+'_exact_filtration.json'").replace('Exact closed t=1 Punit h1 branch k=1/2,e²=-3/2','Exact closed u²-4u+9=0, selected branch, projective d=1 pointchart');Path('work/4098_point_exception_exact_filtration.py').write_text(s)
