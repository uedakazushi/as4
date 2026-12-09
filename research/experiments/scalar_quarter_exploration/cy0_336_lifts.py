from pathlib import Path
import json
specs=json.loads(Path('work/336_forcing_specs.json').read_text());packed={}
for tail in ['w1_11','y1_101','u1_11']+list(specs):
 if tail in specs:
  nil,gs,js,D=specs[tail];powers={int(l.split()[1].split('|')[0]):int(l.split('|')[1])for l in Path('work/336_bd_'+tail+'_forcing.log').read_text().splitlines()if l.startswith('POWER')};assert len(powers)==len(gs)*len(js);ee=[powers[j+1]for j in range(len(powers))];ts=['H['+str(j)+']^'+str(e)for j,e in nil]+['(('+D+')*('+g+')*H['+str(j)+'])^'+str(e)for (g,j),e in zip([(g,j)for g in gs for j in js],ee)];packed[tail]={'nil':nil,'g':gs,'j':js,'D':D,'powers':ee}
 else:ts=['H['+str(j)+']^2'for j in range(1,7)];packed[tail]={'simple':True}
 out='work/336_bd_'+tail+'_witness.txt';Path(out).unlink(missing_ok=True);txt='< "work/336_N3_sf_bd_'+tail+'_data.sing";ideal Targets='+','.join(ts)+';matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+out+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n';Path('work/336_bd_'+tail+'_lift.sing').write_text(txt)
Path('work/336_lift_specs.json').write_text(json.dumps(packed,indent=2)+'\n')
