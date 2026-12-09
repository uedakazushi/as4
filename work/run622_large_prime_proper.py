from pathlib import Path
text=Path('work/617_affine_proper_mod.sing').read_text().replace('ring r=1009,','ring r=2147483647,').replace('617_affine_proper_mod_basis','622_large_prime_proper_basis');Path('work/622_large_prime_proper.sing').write_text(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','622_large_prime_proper.sing').replace('596_full_pfaffian_solve.log','622_large_prime_proper.log').replace('596_solve_report.json','622_solve_report.json').replace("'field_characteristic':1009","'field_characteristic':2147483647"))
