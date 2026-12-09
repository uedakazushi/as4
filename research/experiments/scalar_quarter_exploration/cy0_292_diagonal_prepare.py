import json,sympy as s
from pathlib import Path
j=json.load(open('work/292_ss_chart.json'));x,y=s.symbols('x y');pp=[s.expand(s.sympify(p).subs(x,1))for p in j['pfaffians']];H=[s.factor(s.sympify(p).subs(x,1))for p in j['H']];pp=[p for p in pp if p];print('diagonal',len(pp),'H0',H[0],flush=True)
base='LIB "primdec.lib";\nring r=(0,y),('+','.join(j['variables'])+'),dp;\nshort=0;option(redSB);option(redTail);\nideal I='+','.join(str(p).replace('**','^')for p in pp)+';\nideal H='+','.join(str(p).replace('**','^')for p in H)+';\nprint("DIAGONAL_DATA_READY");ideal G=std(I);print("DIAGONAL_GB_READY");print(size(G));print(dim(G));\nideal J=sat(I,ideal(H[1]));print("DIAGONAL_H0_SAT_READY");print(J);write("work/292_diagonal_sat0.txt",J);\nquit;\n'
Path('work/292_diagonal.sing').write_text(base)
