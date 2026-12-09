import json,sympy as s
from pathlib import Path
p=json.load(open('work/292_ss_chart.json'));chosen=[j for j,ix in enumerate(p['pf_indices'])if set(range(6))<=set(ix)];assert len(chosen)==10
base='LIB "primdec.lib";\nring r=(0,x,y),('+','.join(p['variables'])+'),dp;\nshort=0;option(redSB);option(redTail);\nideal I='+','.join(p['pfaffians'][j].replace('**','^')for j in chosen)+';\npoly H='+p['H'][0].replace('**','^')+';\nprint("TEN_SCHUR_PFAFFIANS_READY");\n'
base+='ideal J=sat(I,ideal(H));print("SCHUR_SAT_READY");print(J);write("work/294_schur_saturation.txt",J);quit;\n'
Path('work/294_schur_saturation.sing').write_text(base);Path('work/294_schur_indices.json').write_text(json.dumps(chosen)+'\n');print('Prepared ten Pfaffians for the principal-six H_ab chart.')
