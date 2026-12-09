from pathlib import Path
p=Path('work/5431_rational_quadric_generic_point.py').read_text();a=p.index('st=time.monotonic();');b=p.index("m=construct_homogeneous_candidate_model('.')")
head="""st=time.monotonic();vs=sp.Symbol('v');K=GaussianMultivariateFunctionField(vs);E=IteratedQuadraticAlgebra(K,3);F=E;U=F(-7)+4*F.generator;V=F(K(vs));z=F(-1)/3;r=F(K(sp.I))*F.generator/3;UU,VV=U,V;D=F(3)
assert U*U+14*U+1==F.zero and r*r==z
alpha=-4*U+3*V-1;b=12*U*U-16*U*V+3*V*V+24*U-10*V-1;T=8*U*U-8*U*V+V*V+40*U-6*V+1;assert alpha*alpha*z*z+2*b*z+T==F.zero
cc=-(16*U*U-10*U*V+V*V+6*U-1+(8*U*U-10*U*V+3*V*V+6*U-4*V+1)*z)/(8*U*(U-1));ii=F(K(sp.I));print('ZMINUS_THIRD_EXCEPTION_FIELD_READY',time.monotonic()-st,flush=True)
"""
p=p[:a]+head+p[b:];p=p.replace('5431_rational_quadric_scaled_cache','5437_zminus_third_scaled_cache').replace('5431_rational_quadric_generic_point.json','5437_zminus_third_generic_point.json')
Path('work/5437_zminus_third_generic_point.py').write_text(p)
