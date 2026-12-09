from pathlib import Path
spec=[('N3_c_001',[1,3,4,5,6,8,9],False),('N3_c_010',['xi5','xi6','xi3*xi4'],True),('N3_c_011',['xi5'],True)]
for name,gs,allh in spec:
 targets=[('xi'+str(g)if isinstance(g,int)else g)+'*H['+str(j+1)+']'for g in gs for j in(range(6)if allh else[2])]
 txt='< "work/327_'+name+'_data.sing";ideal G=std(I);ideal T='+','.join(targets)+';int j,e;for(j=1;j<=size(T);j++){for(e=1;e<=5;e++){if(reduce(T[j]^e,G)==0){print("POWER "+string(j)+" "+string(e));break;}}}quit;\n';Path('work/330_'+name+'_inspect.sing').write_text(txt)
