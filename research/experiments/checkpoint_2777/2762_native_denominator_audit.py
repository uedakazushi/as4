from pathlib import Path
src=Path('work/2761_surface_raw_cover.py').read_text();a=src.index(' def regular(c):');b=src.index(' def rankcert(',a)
src=src[:a]+''' native_allowed=B.from_sympy(base_open).real
 def native_unit(poly):
  while poly.total_degree()>0:
   gg=poly.gcd(native_allowed)
   if gg.total_degree()==0:return False
   poly=poly//gg
  return True
 def norm_residual(nn):
  assert native_unit(nn.den)
  nr,ni=nn.real,nn.imag
  while True:
   gg=nr.gcd(ni).gcd(native_allowed)
   if gg.total_degree()==0:break
   nr,ni=nr//gg,ni//gg
  value=type(nn)(B,nr,ni,B.polynomial_one,False)
  kk=B.to_fraction_field(KK,value)
  return s.Poly(kk.numer.as_expr(),x,r,domain=s.QQ_I).monic()
 def regular(c):
  for aa in [c.a,c.b]:
   key=str(aa.den)
   if key in den_checked:continue
   assert native_unit(aa.den),('POLE_RAW_REAL_DEN',key)
   den_checked.add(key)
'''+src[b:]
src=src.replace("assert residual(co.denom).total_degree()==0\n     pp=residual(co.numer)","assert native_unit(dd.norm().den)\n     pp=norm_residual(dd.norm())")
src=src.replace("'norm_denominator':str(co.denom.as_expr())}","'norm_denominator':str(co.denom.as_expr()),'residual_numerator':str(pp.as_expr())}")
src=src.replace("pp=s.Poly(s.sympify(item['norm_numerator'],locals=local),x,r,domain=s.QQ_I)","pp=s.Poly(s.sympify(item['residual_numerator'],locals=local),x,r,domain=s.QQ_I)")
# The raw denominator criterion is stronger than regularity; if it passes all poles are inside the real candidate divisor.
src=src.replace('2761_current','2762_current').replace('2761_failed','2762_failed').replace('2761_surface_raw_cover.json','2762_surface_raw_cover.json');Path('work/2762_surface_raw_cover.py').write_text(src)
