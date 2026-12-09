import sys;sys.path.insert(0,'code')
from pathlib import Path
source=Path('code/verify_scalar_quarter_finite_three_quantum_weyl.py').read_text();source=source.replace('for lam in (1,2):','for lam in (2,):');source=source.split('    expect=')[0]+'    print("WEYL_COORDINATES",[(j,str(s.factor(co)))for j,co in enumerate(coords)if co!=0],flush=True)\n';exec(source)
