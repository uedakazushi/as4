from pathlib import Path
import struct,subprocess,json
# span(e0,e1), with polynomial coefficients; e2 must survive generic elimination.
cols=[{10:[0,1]},{10:[1],11:[1,1]},{10:[0,1,1],11:[1,2,1]},{12:[1]}]
f=Path('work/4196_univariate_control.bin').open('wb');f.write(struct.pack('<IIII',0x4153345A,0,2,2))
for key,col in enumerate(cols):
 f.write(struct.pack('<II',key,len(col)))
 for row,cc in col.items():f.write(struct.pack('<QI',row,len(cc)));f.write(struct.pack('<'+'q'*len(cc),*cc))
f.close();r=subprocess.run(['work/4193_two_thread_univariate_fractionfree','work/4196_univariate_control.bin','work/4196_univariate_control','5'],capture_output=True,text=True,check=True);Path('work/4196_univariate_control.txt').write_text(r.stdout+r.stderr);d=json.load(open('work/4196_univariate_control.json'));assert d['target_zero_count']==1 and d['target_rows']==[0,1] and d['partial_pivot']is False;print('PASS_UNIVARIATE_EXACT_POSITIVE_AND_NEGATIVE_CONTROL')
