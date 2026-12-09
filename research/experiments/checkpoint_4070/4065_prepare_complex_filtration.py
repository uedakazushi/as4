from pathlib import Path
s=Path('work/4051_t_one_exact_setup.py').read_text();a=s.index('begin=time.monotonic()');b=s.index('t=lf(th);');s=s[:a]+"""begin=time.monotonic();nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,2)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
J=NativeQuadraticFunctionField(H,3)
def lj(c):return NativeQuadraticFraction(J,c,H.zero)
F=NativeQuadraticFunctionField(J,5)
def lf(c):return NativeQuadraticFraction(F,c,J.zero)
def lbF(c):return lf(lj(lh(c)))
ub=B(4+3*sp.I);th=(3+lh(B(sp.I)))*H.generator/2;kh=(55-13*lh(ub))/(th*(lh(ub)-7));nn=(-lj(th)+lj(lh(B(1+sp.I))*H.generator)*J.generator/2)/2
"""+s[b:];s=s.replace('t=lf(th);k=lf(kh);e=F.generator','t=lf(lj(th));k=lf(lj(kh));e=3*lf(lj(H.generator)*J.generator)*F.generator/lbF(ub-7)');s=s.replace('im=lf(lh(B(sp.I)))','im=lbF(B(sp.I))');a=s.index('prime=1009;');b=s.index('def matnull');s=s[:a]+"""nm=0
for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(2,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)
 if imroots and dmroots and jmroots and emroots:break
assert emroots and dmroots and jmroots;imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0])
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sj(c):return(sh(c.a)+jm*sh(c.b))%prime
def sample(c):return(sj(c.a)+em*sj(c.b))%prime
assert not(nn*nn+lj(th)*nn+1)
assert not(3*e*e-((t*t-6)+2*t*k-2*k*k))
print('EXACT_T_COMPLEX_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,'sample',prime,dm,jm,em,flush=True)
"""+s[b:];s=s.replace('return list(map(eb,[c.a.a,c.a.b,c.b.a,c.b.b]))','return list(map(eb,comps(c)))');Path('work/4065_t_complex_exact_setup.py').write_text(s)
s=Path('work/4051_t_one_auxiliary_quadratic.py').read_text().replace('work/4051_t_one_exact_setup.py','work/4065_t_complex_exact_setup.py').replace('work/4051_t_one_auxiliary_quadratic.json','work/4065_t_complex_auxiliary_quadratic.json').replace('def comps(c):return[c.a.a,c.a.b,c.b.a,c.b.b]','def comps(c):\n if isinstance(c,NativeQuadraticFraction):return comps(c.a)+comps(c.b)\n return[c]').replace('lf(H(GaussianMultivariateFraction(B,den,B.polynomial_zero,common)))','lbF(GaussianMultivariateFraction(B,den,B.polynomial_zero,common))');Path('work/4065_t_complex_auxiliary_quadratic.py').write_text(s)
s=Path('work/4051_t_one_exact_filtration.py').read_text();a=s.index('for candidate_prime');b=s.index('def sampleQ');s=s[:a]+"""for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(2,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(5,prime,all_roots=True)
 if not(imroots and dmroots and jmroots and emroots):continue
 imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0]);qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
 if qroots:break
assert qroots;qm=int(qroots[0]);sampleF=sample
"""+s[b:];s=s.replace('work/4051_t_one_auxiliary_quadratic.py','work/4065_t_complex_auxiliary_quadratic.py').replace('4051_t_one_exact_filtration.json','4065_t_complex_exact_filtration.json').replace('P.norm().norm()','P.norm().norm().norm()').replace('Exact closed t=1 Punit h1 branch k=1/2,e²=-3/2','Exact closed u=4+3i,t²=u Punit h1 branch k=(55-13u)/(t(u-7)),U²=270/(u-7)²');Path('work/4065_t_complex_exact_filtration.py').write_text(s)
