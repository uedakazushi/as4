from pathlib import Path
s=Path('code/diagonal_quadratic_collision_model.py').read_text();a=s.index(" if branch=='quadratic':coeff=");b=s.index(' read=lambda q:',a);s=s[:a]+""" assert branch in ['h1','quadratic'] and not full_nil
 from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
 B=GaussianMultivariateFunctionField(hs if branch=='quadratic' else nv);K=None
 if branch=='quadratic':h0=B(hs);n0=h0+1+1/h0;sub={ys:hs+1+1/hs,ts:0};parameter=hs;at=h0
 else:h0=B.one;n0=B(nv);sub={hs:1,ys:nv,ts:0};parameter=nv;at=n0
"""+s[b:]
a=s.index(' D=b*b-4*A*c');b=s.index(' z,o=F.zero,F.one',a);s=s[:a]+""" D=b*b-4*A*c;assert full_norm(D)
 H=IteratedQuadraticAlgebra(B,D);sH=(-H(b)+H.generator)/(2*H(A));assert not(H(A)*sH*sH+H(b)*sH+H(c));f2=evaluate(f_square,{parameter:H(at),ss:sH},H);assert full_norm(f2)
 F=IteratedQuadraticAlgebra(H,f2);h,n,s,f=F(H(h0)),F(H(n0)),F(sH),F.generator
"""+s[b:];s=s.replace('v=F(fmpq(str(c)))','v=F(S.Rational(c))').replace('im=F(B(ii))','im=F(B(S.I))');Path('work/4693_generic_diagonal_original_model.py').write_text(s)
print('GENERIC_DIAGONAL_FUNCTION_FIELD_ORIGINAL_MODELS_PREPARED')
