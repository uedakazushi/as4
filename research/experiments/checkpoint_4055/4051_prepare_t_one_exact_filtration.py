from pathlib import Path
s=Path('work/4039_t_axis_exact_setup.py').read_text();a=s.index('begin=time.monotonic()');b=s.index('t=lf(th);');new="""begin=time.monotonic();nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,-3)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
nn=(-H.one+H.generator)/2;th=H.one;kh=H(sp.Rational(1,2));F=NativeQuadraticFunctionField(H,H(sp.Rational(-3,2)))
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
""";s=s[:a]+new+s[b:];a=s.index('prime=1009;');b=s.index('def matnull');new="""prime=1009;nm=0;imod=469;dm=int(sp.sqrt_mod(-3,prime,all_roots=True)[0]);em=int(sp.sqrt_mod((-3*pow(2,-1,prime))%prime,prime,all_roots=True)[0])
def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sample(c):return(sh(c.a)+em*sh(c.b))%prime
print('EXACT_T_ONE_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,'sample',prime,dm,em,flush=True)
""";s=s[:a]+new+s[b:];s=s.replace('lf(lh(nn))','lf(nn)').replace('lf(lh(1/nn))','lf(1/nn)').replace('EXACT_T_AXIS','EXACT_T_ONE');Path('work/4051_t_one_exact_setup.py').write_text(s)
s=Path('work/4040_t_axis_auxiliary_quadratic.py').read_text().replace('work/4039_t_axis_exact_setup.py','work/4051_t_one_exact_setup.py').replace('work/4040_t_axis_auxiliary_quadratic.json','work/4051_t_one_auxiliary_quadratic.json');Path('work/4051_t_one_auxiliary_quadratic.py').write_text(s)
s=Path('work/4041_t_axis_exact_filtration.py').read_text().replace('work/4040_t_axis_auxiliary_quadratic.py','work/4051_t_one_auxiliary_quadratic.py').replace('work/4041_t_axis_exact_filtration.json','work/4051_t_one_exact_filtration.json');Path('work/4051_t_one_exact_filtration.py').write_text(s)
