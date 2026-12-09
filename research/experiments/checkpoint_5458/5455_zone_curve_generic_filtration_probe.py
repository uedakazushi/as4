from pathlib import Path
p=Path('work/5435_universal_rational_surface_filtration_run.py').read_text().replace('5434_rational_surface_generic_point.py','5451_zone_curve_generic_point.py').replace('range(2,12),range(1,15)','range(2,60),[0]').replace('*pow(at[1],int(ex[1]),p)','')
p=p.replace('5435_universal_rational_surface_filtration.json.gz','5455_zone_curve_generic_filtration.json.gz').replace('PASS_GENERIC_SUNIT_RATIONAL_SURFACE_KOSZUL_FILTRATION','PASS_ZONE_GENERIC_CURVE_KOSZUL_FILTRATION');Path('work/5455_zone_curve_generic_filtration_run.py').write_text(p)
