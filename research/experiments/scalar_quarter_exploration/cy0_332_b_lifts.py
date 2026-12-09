from pathlib import Path
sets={'000':['xi4','xi2*xi3','xi2*xi5','xi2*xi6','xi3*xi6','xi5*xi6'],'010':['xi1','xi2','xi3','xi6'],'100':['xi3','xi4','xi5','xi2*xi6'],'110':None}
for bits,gs in sets.items():
 targets=['(('+g+')*H['+str(j)+'])^2' for g in gs for j in range(1,7)]if gs else['H['+str(j)+']^2'for j in range(1,7)];out='work/332_b_'+bits+'_witness.txt';Path(out).unlink(missing_ok=True);txt='< "work/327_N3_b_'+bits+'_data.sing";ideal Targets='+','.join(targets)+';matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/332_b_'+bits+'_lift.sing').write_text(txt)
