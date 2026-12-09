from pathlib import Path
for name,ids in [('N3_bc_s0_01',[1,3,4,5,6]),('N3_bc_s0_11',[1,2,3,4,5,6])]:
 target='work/327_'+name+'_witness.txt';Path(target).unlink(missing_ok=True)
 script='< "work/327_'+name+'_data.sing";\nideal T='+','.join('H['+str(j)+']^2'for j in ids)+';matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int a,b;for(a=1;a<=nrows(W);a++){for(b=1;b<=ncols(W);b++){if(W[a,b]!=0){write("'+target+'",string(a)+"|"+string(b)+"|"+string(W[a,b]));}}}quit;\n'
 Path('work/327_'+name+'_lift.sing').write_text(script)
