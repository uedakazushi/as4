from pathlib import Path
sets=[('square_axis_force','fat_free_cd_square_axis',['xi1','xi5'],[]),('square_other_nil','fat_free_cd_square_other',[],[]),('nonsquare_axis_force','fat_free_cd_nonsquare_axis',['xi0','xi4','2*xi2-xi5'],[]),('nonsquare_other_force','fat_free_cd_nonsquare_other',['xi3','xi5'],[])]
for name,tail,gs,extra in sets:
 out='work/348_'+name+'_witness.txt';exp='work/348_'+name+'_exponents.txt';Path(out).unlink(missing_ok=True);Path(exp).unlink(missing_ok=True)
 txt='< "work/348_'+tail+'_data.sing";'
 if extra:
  txt+='int np=ncols(matrix(I));'+''.join('I[np+'+str(j+1)+']='+g+';'for j,g in enumerate(extra))
 txt+='ideal G=std(I);ideal B='+','.join('('+g+')*H['+str(j)+']'for g in gs or['1']for j in range(1,7))+';ideal Targets;int j,e;for(j=1;j<=ncols(matrix(B));j++){for(e=1;e<=8;e++){if(reduce(B[j]^e,G)==0){Targets[j]=B[j]^e;write("'+exp+'",string(e));break;}}if(e==9){print("FAILED_NILPOTENCE");quit;}}matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/348_'+name+'_lift.sing').write_text(txt)
