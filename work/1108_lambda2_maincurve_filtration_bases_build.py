from pathlib import Path
text=Path('work/1106_lambda2_maincurve_apolar.py').read_text();start=text.index("P=s.eye(4);");end=text.index("TT=s.kronecker_product",start)
for name,(j,k)in {'bc':(1,2),'ab':(0,1),'ac':(0,2),'ad':(0,3),'bd':(1,3),'cd':(2,3)}.items():
 t=text[:start]+f'P=s.eye(4);P[{j},{j}]=P[{j},{k}]=P[{k},{j}]=1;P[{k},{k}]=-1;'+text[end:];t=t.replace('1106_lambda2_maincurve_apolar_report','1108_lambda2_maincurve_'+name+'_apolar_report');Path('work/1108_lambda2_maincurve_'+name+'_apolar.py').write_text(t)
