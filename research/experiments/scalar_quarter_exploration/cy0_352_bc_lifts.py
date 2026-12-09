from pathlib import Path
for name,indices in [('BC_G',range(1,7)),('BC_H',range(1,4)),('BC_J',range(1,7)),('BC_K',range(1,4)),('BC_L0',[1,3,4,5,6]),('BC_L1',range(1,7))]:
 prefix='work/352_'+name+'_lift'
 for suff in ['_exponents.txt','_witness.txt']:Path(prefix+suff).unlink(missing_ok=True)
 bases=['H['+str(j)+']'for j in indices]
 src='< "work/352_'+name+'_data.sing";ideal T='+','.join(h+'^2'for h in bases)+';matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int j,k;for(j=1;j<=nrows(W);j++){for(k=1;k<=ncols(W);k++){if(W[j,k]!=0){write("'+prefix+'_witness.txt",string(j)+"|"+string(k)+"|"+string(W[j,k]));}}}quit;';Path(prefix+'.sing').write_text(src)
