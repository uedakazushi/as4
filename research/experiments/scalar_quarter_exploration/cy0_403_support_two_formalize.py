import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
slug='scalar_quarter_one_point_two_syzygy_support_excluded'
files={'full':'401_filtered_core.json','rank2':'402_rank2_filtered_core.json','omitac':'402_omitac_filtered_core.json','omitbc':'402_omitbc_filtered_core.json'};records=[]
for tag,f in files.items():
 rec=json.load(open('work/'+f));M=s.Matrix(rec['M']);N=s.Matrix(rec['N']);cols=list(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M[:,cols].T).convert_to(s.QQ_I).rref()[1]);np=list(DomainMatrix.from_Matrix(N).convert_to(s.QQ_I).rref()[1]);rec={'name':tag,'N':rec['N'],'kernel_cols':np,'kernel_det':str(s.expand(N[:,np].det())),'constraint_rows':rows,'constraint_cols':cols,'constraint_det':str(s.expand(M[rows,cols].det()))};records.append(rec);print(tag,N.rows,rec['kernel_det'],rec['constraint_det'])
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':records},indent=2)+'\n')
