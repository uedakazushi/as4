exec(open('work/cy0_370_transform.py').read().split("print('MIXED_FLAG")[0])
p0,q0,r0=s.symbols('p0 q0 r0');U=V(p0,q0,1,r0,0);T=V(q0-s.Rational(1,4),p0+s.Rational(1,4),1,r0+4*(p0-q0)+1,0);det=space(U,T,{a:-a,b:b+4*(c-d)-a,c:d+a/2,d:c+a/2});print('REFLECTION_SPACE_DET',det)
D=p0-q0;newD=-D-s.Rational(1,2);assert s.expand((r0+4*D+1-4*newD**2).subs(r0,4*D**2))==0
old=D*D+p0;new=newD*newD+q0-s.Rational(1,4);assert s.expand(new-old)==0
assert s.expand((4*newD-1).subs(p0,q0+s.Rational(1,4)))==-4
print('AF_BOUNDARY_ALL_ADMISSIBLE_POINTS_COVERED_BY_TWO_CHARTS_PASS')
