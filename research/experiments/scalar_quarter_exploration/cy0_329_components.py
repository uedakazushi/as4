from pathlib import Path
for name in ['N3_c_000','N3_c_001','N3_c_010','N3_c_011','N3_c_101']:
 target='work/329_'+name+'_components.txt';Path(target).unlink(missing_ok=True)
 Path('work/329_'+name+'_components.sing').write_text('< "work/327_'+name+'_data.sing";list L=minAssGTZ(I);print("COMPONENTS "+string(size(L)));int j;for(j=1;j<=size(L);j++){ideal G=std(L[j]);print("COMP "+string(j)+" SIZE "+string(size(G)));G;print("H_MOD");reduce(H,G);write("'+target+'",L[j]);}quit;\n')
