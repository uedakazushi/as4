from pathlib import Path
exec(Path('work/5525_generic_K_deformation_point_model.py').read_text())
q=Q.square/(U*U-1);assert all(ex[0]==0 for pp in[q.real,q.imag,q.den]for ex in pp.monoms())
print('POINT_DISC_FACTOR',S.factor(F.to_sympy(q),extension=S.I),flush=True)
for ci,s in enumerate(json.load(open('work/5529_K_deformation_four_patch_factor_cover.json'))['common_bad_components']):
 f=__import__('flint').fmpq_mpoly(s,F.context)
 def has(v):
  if isinstance(v,GaussianMultivariateFraction):return not divmod(v.den,f)[1]
  return has(v.a)or has(v.b)
 poles=[(name,sum(has(v)for v in vv))for name,vv in [('W',W),('points',[v for pt in points for v in pt]),('Qsquare',[Q.square])]]
 print('COMMON_COMPONENT_REGULARITY',ci,poles,'Qdisc_zero',not divmod(Q.square.real**2+Q.square.imag**2,f)[1],flush=True)
