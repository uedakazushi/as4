from pathlib import Path
for name,bases in [('C_cd_B1T2',['H[2]','H[3]']),('C_cd_B2T3',['H['+str(j)+']'for j in range(1,7)]),('C_cd_B2T1',['H[1]','H[3]','H[4]','H[5]','H[6]','xi2*H[2]','xi4*H[2]','xi6*H[2]','(2*xi1+xi5)*H[2]'])]:
 prefix='work/351_'+name+'_lift'
 for suff in ['_exponents.txt','_witness.txt']:Path(prefix+suff).unlink(missing_ok=True)
 s='< "work/351_'+name+'_data.sing";ideal G=std(I);ideal B='+','.join(bases)+';ideal Targets;int j,e;for(j=1;j<=ncols(matrix(B));j++){for(e=1;e<=8;e++){if(reduce(B[j]^e,G)==0){Targets[j]=B[j]^e;write("'+prefix+'_exponents.txt",string(e));break;}}if(e==9){print("FAILED_NILPOTENCE");quit;}}matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+prefix+'_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;'
 Path(prefix+'.sing').write_text(s)
