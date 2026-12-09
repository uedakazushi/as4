from pathlib import Path
sets={'000':['xi4','xi2*xi3','xi2*xi5','xi2*xi6','xi3*xi6','xi5*xi6'],'010':['xi1','xi2','xi3','xi6'],'100':['xi3','xi4','xi5','xi2*xi6']}
for bits,gs in sets.items():
 targets=['('+g+')*H['+str(j)+']' for g in gs for j in range(1,7)]
 txt='< "work/327_N3_b_'+bits+'_data.sing";ideal G=std(I);ideal Targets='+','.join(targets)+';int j,e;for(j=1;j<=ncols(matrix(Targets));j++){for(e=1;e<=4;e++){if(reduce(Targets[j]^e,G)==0){print("POWER "+string(j)+"|"+string(e));break;}}}quit;\n';Path('work/332_b_'+bits+'_inspect.sing').write_text(txt)
