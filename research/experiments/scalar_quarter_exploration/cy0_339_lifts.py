from pathlib import Path
names=['w1y1','w1y0t1','w1y0t0','w0y1v1','w0y0v1x1']
for tail in names:
 out='work/339_bcdiff_'+tail+'_witness.txt';Path(out).unlink(missing_ok=True);txt='< "work/339_N3_sf_bcdiff_'+tail+'_data.sing";ideal Targets=H[1]^2,H[2]^2,H[3]^2,H[4]^2,H[5]^2,H[6]^2;matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/339_bcdiff_'+tail+'_lift.sing').write_text(txt)
