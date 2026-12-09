from pathlib import Path
import json
for name in ['BD_A','BD_B','BD_C','BD_D','BD_E0','BD_E1','BD_A_x0','BD_A_tm1','BD_B_x0','BD_C_x1']:
 r=json.loads(Path('work/353_'+name+'_pf.json').read_text());indices=[j+1 for j,h in enumerate(r['H'])if h!='0'];prefix='work/353_'+name+'_lift';Path(prefix+'_witness.txt').unlink(missing_ok=True)
 src='< "work/353_'+name+'_data.sing";ideal T='+','.join('H['+str(j)+']^2'for j in indices)+';matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int j,k;for(j=1;j<=nrows(W);j++){for(k=1;k<=ncols(W);k++){if(W[j,k]!=0){write("'+prefix+'_witness.txt",string(j)+"|"+string(k)+"|"+string(W[j,k]));}}}quit;';Path(prefix+'.sing').write_text(src)
