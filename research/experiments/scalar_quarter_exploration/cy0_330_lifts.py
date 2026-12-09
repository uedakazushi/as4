from pathlib import Path
import json,sympy as s

def lift(prefix,targets,path):
 Path(path).unlink(missing_ok=True)
 return prefix+'ideal Targets='+targets+';matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+path+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n'
run=[]
for name in ['N3_c_001','N3_c_010','N3_c_011']:
 if name=='N3_c_001':targets=['H[1]^2','H[2]^4','H[4]^2','H[5]^2','H[6]^3']+['(xi'+str(g)+'*H[3])^'+str(e)for g,e in zip([1,3,4,5,6,8,9],[2,2,2,2,2,2,1])]
 elif name=='N3_c_010':targets=['('+g+'*H['+str(j)+'])^2'for g in['xi5','xi6','xi3*xi4']for j in range(1,7)]+['H[4]^2']
 else:targets=['(xi5*H['+str(j+1)+'])^'+str(e)for j,e in enumerate([1,2,1,1,1,1])]
 n='330_'+name;Path('work/'+n+'_lift.sing').write_text(lift('< "work/327_'+name+'_data.sing";',','.join(targets),'work/'+n+'_witness.txt'));run.append(n)
for family,names in [('c011',['mid','zero','half']),('c101',['global','open','closed','zero','half'])]:
 for name in names:
  n='330_'+family+'_'+name;prefix='< "work/'+n+'_data.sing";';e=2 if family=='c101'and name=='global' else 1
  text=prefix+'ideal Targets;int jj;for(jj=1;jj<=ncols(matrix(T));jj++){Targets[jj]=T[jj]^'+str(e)+';}matrix W=lift(I,Targets);print(matrix(I)*W-matrix(Targets));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("work/'+n+'_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n'
  Path('work/'+n+'_witness.txt').unlink(missing_ok=True);Path('work/'+n+'_lift.sing').write_text(text);run.append(n)
Path('work/330_lifts.sh').write_text('\n'.join('timeout 90 /workspace/as4-tools/singular-run work/'+n+'_lift.sing > work/'+n+'_lift.log 2>&1'for n in run)+'\n')
