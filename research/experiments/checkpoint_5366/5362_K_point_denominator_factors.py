from pathlib import Path
import json
src=Path('work/5357_K_generic_filtration.py').read_text();exec(src[:src.index("ref=json.load")])
def factor_ps(polys):
 factors={}
 for pol in polys:
  if not pol:continue
  dd=pol.to_dict();de=max(ex[0]for ex in dd);pp=fmpq_poly([dd.get((j,),0)for j in range(de+1)])
  for fac,n in pp.factor()[1]:
   if fac.degree():fac=fac/fac.leading_coefficient();factors[str(fac)]=True
 return list(factors)
def den(v):
 if isinstance(v,GaussianMultivariateFraction):return[v.den]
 return den(v.a)+den(v.b)
report={}
for name,values in [('model',d['V']+W),('points',[v for row in points for v in row]),('disc',[Q.square])]:
 report[name+'_den_factors']=factor_ps([p for v in values for p in den(v)])
nn=full_norm(Q.square);report['disc_norm_numerator_factors']=factor_ps([nn.real*nn.real+nn.imag*nn.imag]);Path('work/5362_K_point_denominator_factors.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
