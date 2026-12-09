from pathlib import Path
text=Path('work/615_homogeneous.sing').read_text().replace(',h,g,t),dp',',h,t),dp').replace(',g*z0*z1*z2*z9*z12*z13*z15*z16-t^9','').replace('615_homogeneous_basis','616_homogeneous_proper_basis');Path('work/616_homogeneous_proper.sing').write_text(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','616_homogeneous_proper.sing').replace('596_full_pfaffian_solve.log','616_homogeneous_proper.log').replace('596_solve_report.json','616_solve_report.json'))
