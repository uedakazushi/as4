from pathlib import Path
sets=[('global_nil',[('H['+str(j)+']',e)for j,e in [(1,2),(4,2),(5,2),(6,3)]],None),('ac_chart',[(f'xi{j}',1)for j in [3,4,6,7,8]],2),('ad_chart',[(g,1)for g in ['xi6','xi8','2*xi4+xi7','xi2^2+2*xi3*xi7+4*xi5*xi7']],3)]
for name,ts,chart in sets:
 path='work/347_'+name+'_witness.txt';Path(path).unlink(missing_ok=True)
 txt='< "work/343_one_AG_edim2_data.sing";int np=ncols(matrix(I));'
 if chart:
  for j in range(1,7):txt+='I[np+'+str(j)+']=H['+str(j)+']'+('-1'if j==chart else'')+';'
 txt+='ideal Targets='+','.join('('+g+')^'+str(e)for g,e in ts)+';matrix W=lift(I,Targets);print("RESIDUAL");print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+path+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/347_'+name+'_lift.sing').write_text(txt)
