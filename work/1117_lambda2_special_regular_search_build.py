from pathlib import Path
# Reuse the independent point filtration search, now at the distinguished simple value.
t=Path('work/1106_lambda2_maincurve_apolar.py').read_text().replace("{'n':s.Integer(0)}","{'n':s.Rational(3,4)}").replace('1106_lambda2_maincurve_apolar_report','1117_lambda2_n3quarter_apolar_report');Path('work/1117_lambda2_n3quarter_apolar.py').write_text(t)
t=Path('work/1109_lambda2_weighted_PBW.py').read_text();t=t.replace("for j,co in ","for j,co in ")
t=t.replace(".items()};C=D['matrix']", ".items()};vals={j:s.cancel(co.subs(u,s.Rational(3,4)))for j,co in vals.items()};C=D['matrix']");Path('work/1117_lambda2_n3quarter_PBW.py').write_text(t)
