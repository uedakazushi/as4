from pathlib import Path
exec(Path('work/5495_general_constructed_p_linear_form.py').read_text().split("report={'status'")[0])
print('EXACT_P_EQUALS_2F_OVER_H',pv==[K.zero,2/H,K.zero],flush=True)
for label,vec in [('u',u),('g',g),('j',j)]:
 print(label,flush=True)
 for vv in vec:print('numer',vv.real,'den',vv.den,flush=True)
print('J_MINUS_F_OVER_H2',[str(vv)for vv in add(j,scale(fv,-1/H**2))],flush=True)
