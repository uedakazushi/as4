from pathlib import Path
names=['uw1_diff','uw1_J0_patch','uw1_equal','uw1_zero','u0w1_10_0','u0w1_10_1','u0w1_11_x','u1w0_10_0','u1w0_10_1','u1w0_11_x','uw0_110','uw0_111']
for tail in names:
 out='work/337_bc_'+tail+'_witness.txt';Path(out).unlink(missing_ok=True);txt='< "work/337_N3_sf_bc_'+tail+'_data.sing";ideal Targets=H[1]^2,H[2]^2,H[3]^2,H[4]^2,H[5]^2,H[6]^2;matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/337_bc_'+tail+'_lift.sing').write_text(txt)
