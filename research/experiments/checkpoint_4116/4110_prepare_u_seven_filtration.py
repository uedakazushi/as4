from pathlib import Path
s=Path('work/4065_t_complex_exact_setup.py').read_text();aa=s.index('begin=time.monotonic()');bb=s.index('D=json.load');s=s[:aa]+"""begin=time.monotonic();branch=int(sys.argv[1])if len(sys.argv)>1 else 0;nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,7)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
J=NativeQuadraticFunctionField(H,3)
def lj(c):return NativeQuadraticFraction(J,c,H.zero)
F=NativeQuadraticFunctionField(J,2)
def lf(c):return NativeQuadraticFraction(F,c,J.zero)
def lbF(c):return lf(lj(lh(c)))
alpha=lf(lj(H.generator));beta=lf(J.generator);gamma=F.generator;im=lbF(B(sp.I));t=alpha;nn=(-alpha+beta)/2;f=F.zero if branch==0 else F.one;e=im*beta*gamma/3 if branch==0 else im*alpha*beta/7;w=F.one if branch==0 else-1/t;s=(e-t*f)/2;r=w-2*e;zero=F.zero;one=F.one
assert not(3*e*e+2*w*w-2*t*f*w-(t*t-6)*f*f)
assert not((t*t-7)*w*w+t*(2*t*t-5)*f*w+(t**4-7*t*t+9)*f*f)
V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
"""+s[bb:];aa=s.index('nm=0');bb=s.index('def matnull');s=s[:aa]+"""nm=0
for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(7,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(2,prime,all_roots=True)
 if imroots and dmroots and jmroots and emroots:break
assert emroots and dmroots and jmroots;imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0])
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sj(c):return(sh(c.a)+jm*sh(c.b))%prime
def sample(c):return(sj(c.a)+em*sj(c.b))%prime
assert not(nn*nn+t*nn+1)
print('EXACT_U_SEVEN_R_READY',branch,time.monotonic()-begin,flush=True)
"""+s[bb:];s=s.replace('lf(nn)','nn').replace('lf(1/nn)','1/nn');s=s.replace('rr=next(row for row in constraints if row[3]);rho=-rr[0]/rr[3];assert all(not(row[0]+row[3]*rho)for row in constraints)',"rr=next(row for row in constraints if row[0]or row[3]);use_d_chart=not bool(rr[3]);rho=-rr[3]/rr[0]if use_d_chart else-rr[0]/rr[3];assert all(not(row[0]*rho+row[3])if use_d_chart else not(row[0]+row[3]*rho)for row in constraints)");Path('work/4110_u_seven_exact_setup.py').write_text(s)
s=Path('work/4065_t_complex_auxiliary_quadratic.py').read_text().replace('work/4065_t_complex_exact_setup.py','work/4110_u_seven_exact_setup.py').replace('point=[{zero_m:one},{(1,0):one},{(0,1):one},{zero_m:rho}]','point=[{zero_m:rho if use_d_chart else one},{(1,0):one},{(0,1):one},{zero_m:one if use_d_chart else rho}]').replace('psi0=[Q.one,lq(ell0)+lq(ell1)*qq,qq,lq(rho)]','psi0=[lq(rho)if use_d_chart else Q.one,lq(ell0)+lq(ell1)*qq,qq,Q.one if use_d_chart else lq(rho)]').replace("'work/4065_t_complex_auxiliary_quadratic.json'","'work/4110_branch'+str(branch)+'_point_quadratic.json'");Path('work/4110_u_seven_auxiliary_quadratic.py').write_text(s)
s=Path('work/4065_t_complex_exact_filtration.py').read_text().replace('work/4065_t_complex_auxiliary_quadratic.py','work/4110_u_seven_auxiliary_quadratic.py').replace('sqrt_mod(2,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)','sqrt_mod(7,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(2,prime,all_roots=True)').replace('RQ=[[lq(c)for c in row]for row in R]','normal=psi0[0]+psi0[3];assert normal.norm();psi0=[c/normal for c in psi0]\nRQ=[[lq(c)for c in row]for row in R]').replace('assert out[0].norm();out=[c/out[0]for c in out]','normal=out[0]+out[3];assert normal.norm();out=[c/normal for c in out]').replace("'work/4065_t_complex_exact_filtration.json'","'work/4110_branch'+str(branch)+'_exact_filtration.json'").replace('Exact closed u=4+3i,t²=u Punit h1 branch k=(55-13u)/(t(u-7)),U²=270/(u-7)²','Exact closedu7; branch0 f0w1,branch1f1w=-1/t');Path('work/4110_u_seven_exact_filtration.py').write_text(s)
s=Path('work/4057_t_discriminant_original_Pone.py').read_text().replace('(a/2)**','a**').replace('4057_t_discriminant_original_Pone','4110_u_seven_original_Pone').replace('EXACT_T_DISCRIMINANT','EXACT_U_SEVEN');Path('work/4110_u_seven_original_Pone.py').write_text(s)
