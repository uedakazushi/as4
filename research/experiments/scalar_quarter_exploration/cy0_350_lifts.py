from pathlib import Path
for name,exps in [('C_sb_100',[2]*6),('C_sb_110',[2]*6),('C_sb_001',[2]*6),('C_sc_w1_4',[2,3,2,2,2,2])]:
 out='work/350_'+name+'_nil_witness.txt';Path(out).unlink(missing_ok=True)
 src='< "work/350_'+name+'_data.sing";ideal T;\n'
 for j,e in enumerate(exps,1):src+='T['+str(j)+']=H['+str(j)+']^'+str(e)+';\n'
 src+='matrix W=lift(I,T);ideal D=matrix(I)*W-matrix(T);if(size(D)>0){print("FAIL");quit;}int j,k;for(j=1;j<=nrows(W);j++){for(k=1;k<=ncols(W);k++){if(W[j,k]!=0){write("'+out+'",string(j)+"|"+string(k)+"|"+string(W[j,k]));}}}print("LIFT_PASS");quit;'
 Path('work/350_'+name+'_nil_lift.sing').write_text(src)
p=Path('work/350_C_sd_010_rad.sing');s=p.read_text().replace('sat(I,H)[1]','sat(I,H)');p.write_text(s)
