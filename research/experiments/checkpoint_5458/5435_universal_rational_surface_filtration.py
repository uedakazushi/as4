from pathlib import Path
p=Path('work/5433_universal_Sunit_generic_filtration.py').read_text().replace('5431_rational_quadric_generic_point.py','5434_rational_surface_generic_point.py')
a="zmod=leaf(F.square,at);roots=sp.sqrt_mod(zmod,p,all_roots=True)\n  if not roots or not zmod:continue\n  rm=int(roots[0]);fsample=lambda v:(leaf(v.a,at)+rm*leaf(v.b,at))%p\n  dmod=fsample(Q.square);roots=sp.sqrt_mod(dmod,p,all_roots=True)"
b="rm=0;fsample=lambda v:leaf(v,at)\n  dmod=fsample(Q.square);roots=sp.sqrt_mod(dmod,p,all_roots=True)"
assert a in p;p=p.replace(a,b).replace('5433_universal_Sunit_generic_filtration.json.gz','5435_universal_rational_surface_filtration.json.gz').replace('PASS_GENERIC_SUNIT_RATIONAL_CHART_KOSZUL_FILTRATION','PASS_GENERIC_SUNIT_RATIONAL_SURFACE_KOSZUL_FILTRATION')
Path('work/5435_universal_rational_surface_filtration_run.py').write_text(p)
