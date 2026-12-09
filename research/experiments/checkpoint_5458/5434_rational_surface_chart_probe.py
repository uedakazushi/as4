from pathlib import Path
p=Path('work/5431_rational_quadric_generic_point.py').read_text()
p=p.replace("us,ss=sp.symbols('u s');K=GaussianMultivariateFunctionField(us,ss);U,SS=K(us),K(ss);V=-(SS*SS+2*(U-1)*SS+4*U+1)/(SS*SS-3)","us,ts=sp.symbols('u t');K=GaussianMultivariateFunctionField(us,ts);U,TT=K(us),K(ts);SS=(TT*TT-2*TT-1)/(TT*TT+1);RR=(1-2*TT-TT*TT)/(TT*TT+1);assert SS*SS+RR*RR==2;V=-(SS*SS+2*(U-1)*SS+4*U+1)/(SS*SS-3)")
p=p.replace('F=IteratedQuadraticAlgebra(K,z);r=F.generator;UU,VV=F(U),F(V)', 'assert z==(2-SS*SS)/(SS*SS);F=K;r=RR/SS;assert r*r==z;UU,VV=F(U),F(V)')
p=p.replace(".replace('up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]','up=[z,F_U,F(F.base(S.I)),z];um=[z,F_U,-F(F.base(S.I)),z]')", ".replace('up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]','up=[z,F_U,F(S.I),z];um=[z,F_U,-F(S.I),z]')")
p=p.replace('5431_rational_quadric_scaled_cache','5434_rational_surface_scaled_cache').replace('5431_rational_quadric_generic_point.json','5434_rational_surface_generic_point.json')
p=p.replace("encode(F.square)","encode(z)")
Path('work/5434_rational_surface_generic_point.py').write_text(p)
