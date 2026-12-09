import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from exact_multivariate_hilbert import hilbert
source=Path('work/2035_diagonal_zero_point_scheme.py').read_text().split('p=s.symbols',1)[0];ns={};exec(source,ns);R=ns['R'];K=s.QQ_I;rels=[[(j,k,K.from_sympy(s.expand(R[4*j+k,col]))) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0] for col in range(6)];H,_=hilbert(rels,K,5);print('D0_MAIN_SAMPLE_EXACT_HILBERT',H,flush=True);Path('work/2041_diagonal_zero_main_hilbert.json').write_text(json.dumps({'H':H,'scope':'Onlyfixedcandidatetau2,A=B=C=F1,D=-13/11,E1;notKoszulproof'},indent=2)+'\n')
