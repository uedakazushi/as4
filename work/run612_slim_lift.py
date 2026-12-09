from pathlib import Path
text=Path('work/604_modular_lift.sing').read_text().replace('matrix L=lift(J,ideal(1));','matrix U;\nmatrix L=lift(J,ideal(1),U,"slimgb");');Path('work/612_slim_lift.sing').write_text(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','612_slim_lift.sing').replace('596_full_pfaffian_solve.log','612_slim_lift.log').replace('596_solve_report.json','612_solve_report.json'))
