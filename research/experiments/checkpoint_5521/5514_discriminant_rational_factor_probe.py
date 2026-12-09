from pathlib import Path
exec(Path('work/5507_K_deformation_discriminant_A3_probe.py').read_text().split('print(\'EXACT_SCALED')[0])
def sym(v):
 def pol(q):return sum(S.Rational(str(c))*ks**int(e[0])for e,c in q.to_dict().items())
 return (pol(v.a.real)+S.I*pol(v.a.imag))/pol(v.a.den)
print('UQ=',S.factor(sym(uu),extension=S.I),flush=True)
