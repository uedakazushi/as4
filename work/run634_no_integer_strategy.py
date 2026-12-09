from pathlib import Path
text=Path('work/598_full_pfaffians_rational.sing').read_text().replace('ideal J=','option(nointStrategy);\noption();\nideal J=').replace('598_full_pfaffians_rational_basis','634_no_integer_basis');Path('work/634_no_integer.sing').write_text(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','634_no_integer.sing').replace('596_full_pfaffian_solve.log','634_no_integer.log').replace('596_solve_report.json','634_solve_report.json').replace("'field_characteristic':1009","'field_characteristic':0"))
