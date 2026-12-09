from pathlib import Path
sets={
'w1x1':['H['+str(j)+']^2'for j in range(1,7)],
'v0t1_u0':['H['+str(j)+']^2'for j in range(1,7)],
'v0t1_u1':['H['+str(j)+']^2'for j in range(1,7)],
'v1':['H['+str(j)+']^'+str(e)for j,e in enumerate([2,2,3,3,2],1)]+['(('+g+')*H[6])^'+str(e)for g,e in zip(['xi0','xi1','xi2','xi3','xi4+xi5','xi6','u'],[2,2,1,2,2,2,3])]}
for name,ts in sets.items():
 out='work/335_cd_'+name+'_witness.txt';Path(out).unlink(missing_ok=True);txt='< "work/335_N3_sf_cd_'+name+'_data.sing";ideal Targets='+','.join(ts)+';matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/335_cd_'+name+'_lift.sing').write_text(txt)
