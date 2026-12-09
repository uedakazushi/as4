from pathlib import Path
sets=[('C_cd10_force','C_cd10',['xi6','xi8'],[]),('C_cd10_closed','C_cd10',[],['xi6','xi8','xi2']),('C_cd11_force','C_cd11',['xi5','xi6'],[]),('T_cd0_force','T_cd0',['xi7','xi8','xi9'],[]),('T_cd1_nil','T_cd1',[],[])]
for name,tail,gs,extra in sets:
 out='work/343_'+name+'_witness.txt';exp='work/343_'+name+'_exponents.txt';Path(out).unlink(missing_ok=True);Path(exp).unlink(missing_ok=True)
 txt='< "work/343_one_pencil_'+tail+'_data.sing";'
 if extra:
  txt+='int np=ncols(matrix(I));'+''.join('I[np+'+str(j+1)+']='+g+';'for j,g in enumerate(extra))
 txt+='ideal G=std(I);ideal B='+','.join('('+g+')*H['+str(j)+']'for g in gs or['1']for j in range(1,7))+';ideal Targets;int j,e;for(j=1;j<=ncols(matrix(B));j++){for(e=1;e<=8;e++){if(reduce(B[j]^e,G)==0){Targets[j]=B[j]^e;write("'+exp+'",string(e));break;}}if(e==9){print("FAILED_NILPOTENCE");quit;}}matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/343_'+name+'_lift.sing').write_text(txt)
