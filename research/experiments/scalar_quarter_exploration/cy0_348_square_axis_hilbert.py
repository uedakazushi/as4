import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
F=s.Matrix(json.loads(Path('work/348_fat_free_cd_square_axis_reduced_F.json').read_text())['F']);p,q,r=s.symbols('p q r');K=GaussianField([p,q,r]);rels=[[(k//4,k%4,K.from_sympy(v))for k,v in enumerate(F[:,j])if v]for j in range(11)];dim,rep=hilbert(rels,K,5);print('DIMENSIONS',dim,flush=True)
Path('work/348_square_axis_hilbert.json').write_text(json.dumps({'dimensions':dim,'report':rep},indent=2)+'\n')
