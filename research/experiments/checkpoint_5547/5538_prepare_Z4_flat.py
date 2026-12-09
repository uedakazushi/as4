from pathlib import Path
s=Path('work/5537_K_deformation_Z2_flat_filtration.py').read_text();a=s.index('F0=GaussianMultivariateFunctionField(us)');b=s.index('ref=json.load',a)
block='''B0=GaussianMultivariateFunctionField(us);F0=IteratedQuadraticAlgebra(B0,2);U0=F0(B0(us));ki=2+F0.generator;i0=F0(B0(S.I));beta=F.context.gens()[1]**2-4*F.context.gens()[1]+2
def is_regular(v):return bool(divmod(v.den,beta)[1])
def eval_base(v):
 assert is_regular(v)
 def pol(q):return sum((F0(B0(S.Rational(str(co))))*U0**int(ex[0])*ki**int(ex[1])for ex,co in q.to_dict().items()),F0.zero)
 return(pol(v.real)+i0*pol(v.imag))/pol(v.den)
assert not eval_base(Q.square)
Q0=F0
def spec(v):return eval_base(v.a)
'''
s=s[:a]+block+s[b:];s=s.replace('val(v.a,linear)>=0 and val(v.b,linear)>=0','is_regular(v.a) and is_regular(v.b)').replace('Z2','Z4').replace('work/5537_','work/5538_');Path('work/5538_K_deformation_Z4_flat_filtration.py').write_text(s)
