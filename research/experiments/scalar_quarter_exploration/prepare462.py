from pathlib import Path
for p in Path('work').glob('459_5_*.sing'):
 v=p.read_text();v=v[:v.index('write(')]+'''ideal T=1;
matrix LL=lift(J,T);
for(int aa=1;aa<=nrows(LL);aa++){print("COEFF "+string(aa));print(string(LL[aa,1]));}
quit;
''';Path('work/'+p.name.replace('459_','462_')).write_text(v)
p=Path('work/cy0_459_higher_supports.py');v=p.read_text().replace("if rec['support_size']not in[5,12]:continue","if rec['support_size']!=6:continue").replace("name='459_'","name='463_'");Path('work/prepare463.py').write_text(v)
