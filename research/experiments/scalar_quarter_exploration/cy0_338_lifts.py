from pathlib import Path
names=['u1w1','u0w1_t1','u1w0_t1','u1w0_t0v1','u1w0_t0v0','u0w0_t1v1','u0w0_t1v0x1']
for tail in names:
 out='work/338_bcd_'+tail+'_witness.txt';Path(out).unlink(missing_ok=True);txt='< "work/338_N3_sf_bcd_'+tail+'_data.sing";ideal Targets=H[1]^2,H[2]^2,H[3]^2,H[4]^2,H[5]^2,H[6]^2;matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/338_bcd_'+tail+'_lift.sing').write_text(txt)
