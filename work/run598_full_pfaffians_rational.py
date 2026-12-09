from pathlib import Path
text=Path('work/596_full_pfaffians.sing').read_text().replace('ring r=1009,','ring r=0,').replace('596_full_pfaffians_basis','598_full_pfaffians_rational_basis');Path('work/598_full_pfaffians_rational.sing').write_text(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','598_full_pfaffians_rational.sing').replace('596_full_pfaffian_solve.log','598_full_pfaffian_solve.log').replace('596_solve_report.json','598_solve_report.json').replace("'field_characteristic':1009","'field_characteristic':0"))
