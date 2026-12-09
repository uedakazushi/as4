from pathlib import Path
p=Path('work/5434_rational_surface_generic_point.py').read_text();a=p.index('st=time.monotonic();');b=p.index("m=construct_homogeneous_candidate_model('.')")
head="""st=time.monotonic();us=sp.Symbol('u');K=GaussianMultivariateFunctionField(us);F=K;U=K(us);V=U+2;UU,VV=U,V;z=F.one;r=F.one;D=F.one
alpha=-4*U+3*V-1;b=12*U*U-16*U*V+3*V*V+24*U-10*V-1;T=8*U*U-8*U*V+V*V+40*U-6*V+1;assert alpha*alpha+2*b+T==F.zero
cc=-(16*U*U-10*U*V+V*V+6*U-1+(8*U*U-10*U*V+3*V*V+6*U-4*V+1)*z)/(8*U*(U-1));ii=F(sp.I);print('ZONE_CURVE_FIELD_READY',time.monotonic()-st,flush=True)
"""
p=p[:a]+head+p[b:];p=p.replace('5434_rational_surface_scaled_cache','5451_zone_curve_scaled_cache').replace('5434_rational_surface_generic_point.json','5451_zone_curve_generic_point.json')
Path('work/5451_zone_curve_generic_point.py').write_text(p)
