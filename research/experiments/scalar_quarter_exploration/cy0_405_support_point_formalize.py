import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
slug='scalar_quarter_three_syzygy_support_point'
records=[]
for rec in json.load(open('work/404_off_base.json'))['families']:
 # Reconstruct the low constraint matrix by using the saved complete basis' annihilator.
 # Exact constraint minors are produced below from a short replay of the exploratory generator.
 pass
src=Path('work/cy0_404_support_point_off_base.py').read_text();src=src.replace("records.append({'name':name,'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()],'H':str(H),'E':str(E[0,1]),'identity':test==0})", """cols=list(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1]);rr=list(DomainMatrix.from_Matrix(M[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(34)if j not in cols];NN=(N[:,free].inv(method='DM')*N).applyfunc(s.expand);records.append({'name':name,'N':[[str(v)for v in row]for row in NN.tolist()],'free':free,'constraint_rows':rr,'constraint_cols':cols,'constraint_det':str(s.expand(M[rr,cols].det()))})""")
src=src.replace("Path('work/404_off_base.json')","Path('research_inputs/"+slug+"_witness.json')")
Path('work/cy0_405_generate_witness.py').write_text(src)
