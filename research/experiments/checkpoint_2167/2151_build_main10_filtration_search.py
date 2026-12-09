from pathlib import Path
old=Path('work/1180_fullflag_general_linear_filtration_search.py').read_text();middle=old[old.index('def rb(M):'):old.index('points=')];tail=old[old.index('pointrows='):].replace('1180_fullflag_general_linear_filtration_report.json','2151_main10_linear_filtration.json')
prefix='''import sys,json,itertools;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
ns={};exec(Path('work/2149_double_other_main_candidates.py').read_text().split('H,_=hilbert')[0],ns);K=ns['K'];frame=DM.from_Matrix(ns['data']['frame']).convert_to(K);WW=frame.matmul(ns['CC']).matmul(frame.transpose());w=list(WW.to_Matrix());dims=[1,4,6,4,1];coord={0:DM.from_Matrix(s.ones(1,1)).convert_to(K)};words={0:[0]}
'''
points="points=[s.eye(4)[:,j]for j in range(4)]+[s.Matrix([0,0,1,s.I]),s.Matrix([0,0,1,-s.I])];"
Path('work/2151_main10_filtration_search.py').write_text(prefix+middle+points+tail)
