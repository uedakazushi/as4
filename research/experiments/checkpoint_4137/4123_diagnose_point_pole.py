from pathlib import Path
exec(compile(Path('work/4120_regularized_GF_probe.py').read_text().split('for prime in sp.primerange')[0],'GF_setups','exec'))
r=json.load(open('work/4120_regularized_GF_probe.json'))['records'][0];prime=r['prime'];imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);umod=r['u'];tm=r['t'];nm=r['n'];print('POLE_SAMPLE',prime,umod,tm,nm,flush=True)
for dm0 in sp.sqrt_mod(4*umod-7,prime,all_roots=True):
 dm=int(dm0);ers=sp.sqrt_mod(sh(F.square),prime,all_roots=True);print('H_BRANCH',dm,'U_SQRTS',ers)
 if not ers:continue
 em=int(ers[0]);print('AUX_COMPONENTS')
 for name,v in [('bq',bq),('cq',cq),('qsquare',qsquare)]:
  try:print(name,sample(v))
  except(ZeroDivisionError,ValueError):print(name,'POLE')
 for i,row in enumerate(ppoints):
  for j,(a,b)in enumerate(row):
   try:sample(a);sample(b)
   except(ZeroDivisionError,ValueError):print('POINT_POLE',i,j)
