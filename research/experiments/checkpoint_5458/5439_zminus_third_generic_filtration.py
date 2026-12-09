from pathlib import Path
p=Path('work/5433_universal_Sunit_generic_filtration.py').read_text().replace('5431_rational_quadric_generic_point.py','5437_zminus_third_generic_point.py').replace('range(2,12),range(1,15)','range(2,60),[0]').replace('*pow(at[1],int(ex[1]),p)','')
p=p.replace('5433_universal_Sunit_generic_filtration.json.gz','5439_zminus_third_generic_filtration.json.gz').replace('PASS_GENERIC_SUNIT_RATIONAL_CHART_KOSZUL_FILTRATION','PASS_ZMINUS_THIRD_GENERIC_CURVE_KOSZUL_FILTRATION')
Path('work/5439_zminus_third_generic_filtration_run.py').write_text(p)
