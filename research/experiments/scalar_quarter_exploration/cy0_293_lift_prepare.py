from pathlib import Path
import json,sympy as s
ann=json.load(open('work/293_additive_annihilators.json'));terms=[];labels=[]
for rec in ann:
 for f in rec['forms']:terms.append('('+f.replace('**','^')+')*H['+str(rec['cubic']+1)+']');labels.append([rec['cubic'],f])
Path('work/293_additive_lift_labels.json').write_text(json.dumps(labels,indent=2)+'\n')
cmd='< "work/293_additive_data.sing";\ndegBound=4;ideal T='+','.join(terms)+''';print("LIFT_START");
matrix W=lift(I,T);print("LIFT_READY");print(matrix(I)*W-matrix(T));int a;int b;string ss;
for(a=1;a<=nrows(W);a++){for(b=1;b<=ncols(W);b++){ss=string(a)+"|"+string(b)+"|"+string(W[a,b]);write("work/293_additive_ann_witness.txt",ss);}}
quit;
''';Path('work/293_additive_ann_lift.sing').write_text(cmd)
