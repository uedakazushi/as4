from pathlib import Path
for name in ['C_cd_B1T2','C_cd_B2T1','C_cd_B2T3','C_cd_B3T1']:
 p=Path('work/351_'+name+'_data.sing')
 if not p.exists():continue
 s='< "'+str(p)+'";ideal G=std(I);print("GB_SIZE");print(size(G));int j,e;poly h;for(j=1;j<=6;j++){h=H[j];for(e=1;e<=5;e++){if(reduce(h,G)==0){print("NIL "+string(j)+" "+string(e));break;}h=reduce(h*H[j],G);}if(e==6){print("NOT_NIL "+string(j));}}quit;'
 Path('work/351_'+name+'_powers.sing').write_text(s)
