from pathlib import Path
s=Path('work/4051_t_one_exact_setup.py').read_text();a=s.index('begin=time.monotonic()');b=s.index('t=lf(th);');s=s[:a]+"""begin=time.monotonic();nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,7)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
th=H.generator/2;kh=-th/7;nn=(-H.generator+3*lh(B(sp.I)))/4;F=NativeQuadraticFunctionField(H,H(sp.Rational(-45,28)))
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
"""+s[b:];a=s.index('prime=1009;');b=s.index('def matnull');s=s[:a]+"""nm=0
for candidate_prime in sp.primerange(1009,5000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(7,prime,all_roots=True);emroots=sp.sqrt_mod((-45*pow(28,-1,prime))%prime,prime,all_roots=True)
 if imroots and dmroots and emroots:break
assert emroots and dmroots;imod=int(imroots[0]);dm=int(dmroots[0]);em=int(emroots[0])
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sample(c):return(sh(c.a)+em*sh(c.b))%prime
print('EXACT_T_DISCRIMINANT_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,'sample',prime,dm,em,flush=True)
"""+s[b:];Path('work/4057_t_discriminant_exact_setup.py').write_text(s)
s=Path('work/4051_t_one_auxiliary_quadratic.py').read_text().replace('work/4051_t_one_exact_setup.py','work/4057_t_discriminant_exact_setup.py').replace('4051_t_one_auxiliary_quadratic.json','4057_t_discriminant_auxiliary_quadratic.json');Path('work/4057_t_discriminant_auxiliary_quadratic.py').write_text(s)
s=Path('work/4051_t_one_exact_filtration.py').read_text();a=s.index('for candidate_prime');b=s.index('def sampleQ');s=s[:a]+"""for candidate_prime in sp.primerange(1009,5000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(7,prime,all_roots=True);emroots=sp.sqrt_mod((-45*pow(28,-1,prime))%prime,prime,all_roots=True)
 if not(imroots and dmroots and emroots):continue
 imod=int(imroots[0]);dm=int(dmroots[0]);em=int(emroots[0]);qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
 if qroots:break
assert qroots;qm=int(qroots[0]);sampleF=sample
"""+s[b:];s=s.replace('work/4051_t_one_auxiliary_quadratic.py','work/4057_t_discriminant_auxiliary_quadratic.py').replace('4051_t_one_exact_filtration.json','4057_t_discriminant_exact_filtration.json').replace('Exact closed t=1 Punit h1 branch k=1/2,e²=-3/2','Exact closed t²=7/4 Punit h1 branch k=-t/7,e²=-45/28');Path('work/4057_t_discriminant_exact_filtration.py').write_text(s)
s=Path('work/4053_t_one_original_Pone.py').read_text().replace("ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)));u=ctx.gens();","ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9))+('a',));u=ctx.gens()[:9];a=ctx.gens()[9];").replace("def par(ss):return sum((c for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),fmpq(0))","def par(ss):return sum((c*(a/2)**int(m[2])for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),zero)").replace('z=ctx.constant(c)','z=ctx.constant(c)*(a/2)**int(m[14])').replace("script='ring r=0,('","script='ring r=(0,a),('").replace("'),dp;\\nshort=0;", "'),dp;\\nminpoly=a^2-7;\\nshort=0;").replace('4053_t_one_original_Pone','4057_t_discriminant_original_Pone').replace('EXACT_T_ONE','EXACT_T_DISCRIMINANT');Path('work/4057_t_discriminant_original_Pone.py').write_text(s)
