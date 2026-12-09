from pathlib import Path
s=Path('work/4653_diagonal_quadratic_collision_candidates.py').read_text();s=s.replace("if isinstance(value,NativeQuadraticFraction) and value.F is self.base:","if isinstance(value,NativeQuadraticFraction) and value.F is not self:").replace('return NativeQuadraticFraction(self,value,self.base.zero)','return NativeQuadraticFraction(self,self.base(value),self.base.zero)')
old="K=Field([['1','0'],['5/2','0'],['1','0'],['5/2','0'],['1','0']]);B=Wrapped(K);h0=B(tt);n0=h0+1+1/h0";assert old in s
h1=s.replace(old,"K=Field([['-5/2','0'],['1/2','0'],['1','0']]);B=Wrapped(K);n0=B(tt);h0=B.one").replace('model=models[1]','model=models[0]')
a=h1.index("sp=S.Poly(");b=h1.index(";z,o=F.zero,F.one",a)
h1=h1[:a]+"""sp=S.Poly(S.sympify(model['s_quadratic'],locals=loc),ss);nv=loc['nn'];A=eval_expr(sp.nth(2),{nv:n0},B);b=eval_expr(sp.nth(1),{nv:n0},B);c=eval_expr(sp.nth(0),{nv:n0},B);H=NativeQuadraticFunctionField(B,b*b-4*A*c);sH=(-H(b)+H.generator)/(2*H(A));assert not(H(A)*sH*sH+H(b)*sH+H(c));f2=eval_expr(model['f_square'],{nv:H(n0),ss:sH},H);assert f2
F=NativeQuadraticFunctionField(H,f2);h,n,s,f=F(H(h0)),F(H(n0)),F(sH),F.generator"""+h1[b:]
a=h1.index('# Embeddings');b=h1.index('RQ=',a)
h1=h1[:a]+"""# Choose a simultaneous finite-field embedding of the exact tower, only for pivots.
T=S.Symbol('T');found=False
for prime in S.primerange(1000000000,1000050000):
 prime=int(prime)
 if prime%4!=1:continue
 imod=int(S.sqrt_mod(-1,prime,all_roots=True)[0]);coeff={}
 try:
  for (a,b),co in K.h.to_dict().items():coeff[a]=(coeff.get(a,0)+int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(imod,b,prime))%prime
  roots=S.Poly(sum(co*T**a for a,co in coeff.items()),T,modulus=prime).ground_roots()
  for at in roots:
   at=int(at)%prime
   def sb(a):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(at,ex[0],prime)*pow(imod,ex[1],prime) for ex,co in B(a).p.to_dict().items())%prime
   for km0 in S.sqrt_mod(sb(H.square),prime,all_roots=True):
    km=int(km0)
    def sh(a):return (sb(a.a)+km*sb(a.b))%prime
    for fm0 in S.sqrt_mod(sh(F.square),prime,all_roots=True):
     fm=int(fm0)
     def sf(a):return (sh(a.a)+fm*sh(a.b))%prime
     qroots=[0] if Q is F else S.sqrt_mod(sf(Q.square),prime,all_roots=True)
     if qroots:qm=int(qroots[0]);found=True;break
    if found:break
   if found:break
  if found:break
 except (ZeroDivisionError,ValueError):continue
assert found
def sample(a):return sf(a) if Q is F else (sf(a.a)+qm*sf(a.b))%prime
"""+h1[b:]
a=h1.index('def encodeB(');h1=h1[:a]+"""def encode(a):
 if isinstance(a,Elt):return list(map(str,K.vec(a.p)))
 return [encode(a.a),encode(a.b)]
report={'status':'EXACT_ALL_H1_CONSTRUCTED_CANDIDATES_AT_2n2_PLUSn_MINUS5_ZERO_KOSZUL_AS','scope':'Both quadratic collision coefficients n=(-1±sqrt41)/4, h=1, all four s/f conjugate branches. No original fiber exhaustion asserted yet.','base_n_polynomial':['-5/2','1/2','1'],'s_discriminant':encode(H.square),'f_square':encode(F.square),'auxiliary_square':None if Q is F else encode(Q.square),'points':[[encode(c) for c in row] for row in points],'embedding':[prime,imod,at,km,fm,qm],'all15_original_border_Pf_zero':True,'principal_Pf_unit':True,'all256_twisted_cyclic_coefficients':True,'filtration':result,'unit_norms':197,'seconds':time.monotonic()-st};Path('work/4654_quadratic_collision_h1_AS.json').write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
"""
Path('work/4654_quadratic_collision_h1_AS.py').write_text(h1)
# Retain the full nilpotent s component on the h-quadratic branch.
nil=s[:s.index('# Permit confluent')];a=nil.index('sp=S.Poly(');b=nil.index(';z,o=F.zero,F.one',a)
nil=nil[:a]+"""sp=S.Poly(S.sympify(model['s_quadratic'],locals=loc),ss);A=eval_expr(sp.nth(2),{hs:h0},B);b=eval_expr(sp.nth(1),{hs:h0},B);c=eval_expr(sp.nth(0),{hs:h0},B);D=b*b-4*A*c;assert not D;H=NativeQuadraticFunctionField(B,0);sH=(-H(b)+H.generator)/(2*H(A));assert H.generator and H.generator*H.generator==H.zero;assert not(H(A)*sH*sH+H(b)*sH+H(c));f2=eval_expr(model['f_square'],{hs:H(h0),ss:sH},H);assert f2 and f2.norm() and f2.norm().norm()
F=NativeQuadraticFunctionField(H,f2);h,n,s,f=F(H(h0)),F(H(n0)),F(sH),F.generator"""+nil[b:]
nil+="""
assert P.norm().norm().norm() and s.norm().norm().norm();assert (n*V[4]+2*V[6]-V[3])/(2*V[4])==h
for row in family['linear_rows']:assert not sum((eval_expr(c,{xs:n,ys:n,ts:z},F)*v for c,v in zip(row,V)),z)
def encode(a):
 if isinstance(a,Elt):return list(map(str,K.vec(a.p)))
 return [encode(a.a),encode(a.b)]
r={'status':'EXACT_FULL_NILPOTENT_QUADRATIC_H_MODEL_PUNIT_AND_ORIGINAL_RELATIONS','scope':'2n²+n−5=0, h²+(1−n)h+1=0, full repeated-s conic model including nonzero squarezero epsilon; free length8 per closed n. Not alone whole fiber exhaustion.','base_h_polynomial':['1','5/2','1','5/2','1'],'s_discriminant_zero':True,'s_nilpotent_generator_nonzero_square_zero':True,'s_unit':True,'f_square_unit':True,'f_square':encode(F.square),'principal_Pf_unit_in_full_nilpotent_algebra':True,'all15_original_border_Pf_zero_in_full_nilpotent_algebra':True,'all256_twisted_cyclic_coefficients':True,'all_three_original_linear_conditions_zero':True,'h_recovered_from_original_V_by_unit_s':True,'original_coordinates':[encode(v) for v in V],'seconds':time.monotonic()-st};Path('work/4655_quadratic_collision_full_nil_model.json').write_text(json.dumps(r,indent=2)+'\\n');print(r['status'],r['seconds'],flush=True)
"""
Path('work/4655_quadratic_collision_full_nil_model.py').write_text(nil)
print('H1_AS_AND_FULL_NIL_MODELS_PREPARED')
