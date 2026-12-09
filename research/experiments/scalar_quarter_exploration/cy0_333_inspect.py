from pathlib import Path
sets={
'd000_global':('d_000',['('+g+')*H['+str(j)+']'for g in['xi6','xi8*xi9','xi8*xi5','xi8*xi2','xi8*(xi1^2-4*xi0*xi3)']for j in range(1,7)],''),
'd000_closed':('d_000',['('+g+')*H['+str(j)+']'for g in['xi0*xi5','xi0*(xi2+xi7)','xi5*(xi2+2*xi7)']for j in range(1,7)],'int np=ncols(matrix(I));I[np+1]=xi6;I[np+2]=xi8;'),
'd010':('d_010',['H[1]','H[3]','H[4]','H[5]','H[6]']+['('+g+')*H[2]'for g in['xi9','xi8','xi6','xi5','xi3']],'')}
for label,(name,ts,extra)in sets.items():
 txt='< "work/327_N3_'+name+'_data.sing";'+extra+'ideal G=std(I);ideal Targets='+','.join(ts)+';int j,e;for(j=1;j<=ncols(matrix(Targets));j++){for(e=1;e<=4;e++){if(reduce(Targets[j]^e,G)==0){print("POWER "+string(j)+"|"+string(e));break;}}}quit;\n';Path('work/333_'+label+'_inspect.sing').write_text(txt)
