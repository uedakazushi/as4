from pathlib import Path
s=Path('work/4313_R_infinity_semilocal.py').read_text().replace('projective_scale=nn**3+3','projective_scale=nn**3+5').replace("'polynomial':'n^3 + 3'","'polynomial':'n^3 + 5'").replace("'4313_","'4314_");Path('work/4314_B_infinity_semilocal.py').write_text(s)
