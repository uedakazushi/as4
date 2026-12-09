from pathlib import Path
p=Path('work/4693_generic_diagonal_original_model.py').read_text()
p=p.replace('"""Fresh original candidate algebras at the two roots of 2n²+n−5.\n\nThe quadratic-h branch can retain the full repeated-s component. No AS\nregularity follows from this helper; the caller supplies finite filtrations.\n"""','"""Generic diagonal original algebras in projective V4=1 chart.\nIndependent child; source conics and auxiliary numerators are homogenized.\n"""')
a=p.index(' A,b,c=');b=p.index('\n for k,row in zip',a)
p=p[:a]+''' A,b,c=[evaluate(s_quadratic.nth(k),{parameter:at},B) for k in [2,1,0]];assert full_norm(c)
 D=b*b-4*A*c;assert full_norm(D)
 # Normalize the rational discriminant by extracting all square factors.
 exprD=S.factor(s_quadratic.nth(1)**2-4*s_quadratic.nth(2)*s_quadratic.nth(0));numD,denD=exprD.as_numer_denom();cn,fn=S.factor_list(numD,parameter);cd,fd=S.factor_list(denD,parameter);scale_expr=S.one if hasattr(S,'one') else S.Integer(1);small_expr=cn/cd
 for factor,exponent in fn+[(f,-e) for f,e in fd]:
  q,r=divmod(exponent,2);scale_expr*=factor**q;small_expr*=factor**r
 lam=evaluate(scale_expr,{parameter:at},B);Dsmall=evaluate(small_expr,{parameter:at},B);assert D==lam*lam*Dsmall
 H=IteratedQuadraticAlgebra(B,Dsmall);zH=(-H(b)+H(lam)*H.generator)/(2*H(c));assert not(H(c)*zH*zH+H(b)*zH+H(A))
 zz=S.Symbol('zz')
 def homogeneous(expr,degree):
  pol=S.Poly(S.cancel(expr),ss,ff);assert all(sum(ex)<=degree for ex,co in pol.terms());return S.expand(sum(co*ss**ex[0]*ff**ex[1]*zz**(degree-sum(ex)) for ex,co in pol.terms()))
 f2=evaluate(homogeneous(f_square,2),{parameter:H(at),ss:H.one,zz:zH},H);assert full_norm(f2)
 F=IteratedQuadraticAlgebra(H,f2);h,n,s,f=F(H(h0)),F(H(n0)),F.one,F.generator
 z,o=F.zero,F.one;zcoord=F(zH);values={hs:h,ss:s,ff:f,xs:n,ys:n,ts:z,zz:zcoord};assert all(not evaluate(homogeneous(read(q),2),values,F) for q in family['quadrics']);denexpr=read(family['auxiliary_denominator']);assert not denexpr.has(ss,ff);den=evaluate(denexpr,values,F);assert full_norm(den);u,g,j=[evaluate(homogeneous(read(q),1),values,F)/den for q in family['auxiliary_numerators']];V=[z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*((n-2*h)*s+u);V[3]=(n-2*h)*s-2*u;V[6]=-u;V[8]=h*u;V[11]=zcoord
''' +p[b:]
p=p.replace("else:assert full_norm(4*(n-2)*s-2)","else:assert full_norm(2*zcoord-4*(n-2))")
p=p.replace('assert full_norm(JV[11]) and full_norm(JV[4]);','assert full_norm(JV[4]);')
p=p.replace('JV[11]==4*(n-2)*s-1','JV[11]==4*(n-2)*s-zcoord')
p=p.replace("'f_square':f2,","'f_square':f2,'normalization_scale':F(H(lam)),")
Path('work/4694_generic_diagonal_projective_model.py').write_text(p)
p=Path('work/4693_generic_diagonal_finite_filtration.py').read_text().replace('4693_generic_diagonal_original_model','4694_generic_diagonal_projective_model').replace('4693_generic_diagonal_finite_filtration.json','4694_generic_diagonal_projective_filtration.json')
p=p.replace("model['P'],model['s'],model['f']","model['P'],model['s'],model['f'],model['normalization_scale']")
p=p.replace("full_norm(model['f'])]","full_norm(model['f']),full_norm(model['normalization_scale'])]")
Path('work/4694_generic_diagonal_projective_filtration.py').write_text(p)
