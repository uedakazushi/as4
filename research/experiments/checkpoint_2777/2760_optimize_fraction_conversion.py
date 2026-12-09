from pathlib import Path
s=Path('work/2757_surface_raw_cover.py').read_text();needle='B=B0;K=s.QQ_I.frac_field(x,r)';assert needle in s;s=s.replace(needle,needle+'''
def raw_fraction(target,value):
 assert tuple(target.symbols)==B.parameters
 value=B(value);R=target.field.ring;ii=s.QQ_I.from_sympy(s.I)
 def rat(co):return s.QQ_I.convert(s.QQ(int(co.numerator),int(co.denominator)),s.QQ)
 numerator={mon:rat(co)for mon,co in value.real.to_dict().items()}
 for mon,co in value.imag.to_dict().items():numerator[mon]=numerator.get(mon,s.QQ_I.zero)+ii*rat(co)
 denominator={mon:rat(co)for mon,co in value.den.to_dict().items()}
 return target.field.raw_new(R.from_dict(numerator),R.from_dict(denominator))
B.to_fraction_field=raw_fraction
''');s=s.replace('2757_current','2760_current').replace('2757_failed','2760_failed').replace('2757_surface_raw_cover.json','2760_surface_raw_cover.json');s="import faulthandler\nfaulthandler.dump_traceback_later(45,repeat=True)\n"+s;Path('work/2760_surface_raw_cover.py').write_text(s)
