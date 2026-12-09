import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from functools import lru_cache
ns={};exec(Path('work/1989_toric_S0_candidate.py').read_text().split('for col in range(6)')[0],ns)
w=list(ns['W'].subs(ns['q'],2));tail=Path('work/1915_rank1_apolar_filtration.py').read_text().split('coords={0:s.eye(1)}',1)[1];script='coords={0:s.eye(1)}'+tail;script=script.replace('work/1915_rank1_apolar_filtration.json','work/1990_toric_S0_apolar_filtration.json');exec(script)
