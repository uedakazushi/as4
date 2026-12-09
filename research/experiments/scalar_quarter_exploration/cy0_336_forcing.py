from pathlib import Path
import json
specs={
'w1_10':([(j,2)for j in [1,2,5,6]],['x+1','xi0+xi6','xi1','xi2','xi3','xi4','xi5'],[3,4],'x-1'),
'w1_00':([(j,2)for j in [3,5]],['xi3','xi2+xi6','xi0*xi6','xi4*xi6','(x+1)*xi6','(x-1)*xi1*xi4+xi0*xi5'],[1,2,4,6],'x*(x-1)'),
'u1_01':([(j,2)for j in [1,2,4,5]],['xi6','xi2','xi1+xi3','xi3^2+xi0*xi5'],[3,6],'1'),
'zero_011':([(j,2)for j in [2,4,5,6]],['xi6','xi4','xi2','xi3^2+xi1*xi5'],[1,3],'1'),
'zero_101':([(j,2)for j in [2,4,5]],['xi2','xi4*xi6','xi1^2+xi3^2-xi4*xi5+2*xi0*xi6'],[1,3,6],'1')}
for tail,(nil,gs,js,D)in specs.items():
 ts=['('+D+')*('+g+')*H['+str(j)+']'for g in gs for j in js];txt='< "work/336_N3_sf_bd_'+tail+'_data.sing";ideal G=std(I);ideal Targets='+','.join(ts)+';int j,e;for(j=1;j<=ncols(matrix(Targets));j++){for(e=1;e<=5;e++){if(reduce(Targets[j]^e,G)==0){print("POWER "+string(j)+"|"+string(e));break;}}}quit;\n';Path('work/336_bd_'+tail+'_forcing.sing').write_text(txt)
Path('work/336_forcing_specs.json').write_text(json.dumps(specs,indent=2)+'\n')
