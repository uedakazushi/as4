from pathlib import Path
text=Path('work/601_proper_pfaffians.sing').read_text().replace('ring r=0,','ring r=1009,').replace('601_proper_pfaffians_basis','617_affine_proper_mod_basis');Path('work/617_affine_proper_mod.sing').write_text(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','617_affine_proper_mod.sing').replace('596_full_pfaffian_solve.log','617_affine_proper_mod.log').replace('596_solve_report.json','617_solve_report.json'))
