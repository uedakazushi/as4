from pathlib import Path
sets={
'd000_global':('d_000',['(('+g+')*H['+str(j)+'])^2'for g in['xi6','xi8*xi9','xi8*xi5','xi8*xi2']for j in range(1,7)],''),
'd000_closed':('d_000',['(('+g+')*H['+str(j)+'])^2'for g in['xi0*xi5','xi0*(xi2+xi7)','xi5*(xi2+2*xi7)']for j in range(1,7)],'int np=ncols(matrix(I));I[np+1]=xi6;I[np+2]=xi8;'),
'd010':('d_010',['H[1]^2','H[3]^2','H[4]^2','H[5]^2','H[6]^4']+['(('+g+')*H[2])^2'for g in['xi9','xi8','xi6','xi5','xi3']],''),
'd001':('d_001',['H['+str(j)+']^'+str(e)for j,e in enumerate([2,2,2,2,1,3],1)],''),
'd011':('d_011',['H['+str(j)+']^2'for j in range(1,7)],''),
'd110':('d_110',['xi5^4'],'')}
for label,(name,ts,extra)in sets.items():
 out='work/333_'+label+'_witness.txt';Path(out).unlink(missing_ok=True);txt='< "work/327_N3_'+name+'_data.sing";'+extra+'ideal Targets='+','.join(ts)+';matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/333_'+label+'_lift.sing').write_text(txt)
