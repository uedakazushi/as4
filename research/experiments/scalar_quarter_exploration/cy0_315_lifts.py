from pathlib import Path
import json
targets={
 '22_100_g0':[(j,'u8')for j in[1,2,3,6]]+[(j,'1')for j in[4,5]],
 '22_100_g1':[(j,f)for j in[1,3]for f in['u9','u8','u7','u3+2*u4']]+[(j,'1')for j in[2,4,5,6]],
 '31_100_g0':[(j,'1')for j in range(1,7)],
 '31_010_g0':[(1,f)for f in['u8','2*u7-u9','u1^2','u3^2','u4^2']]+[(j,'1')for j in range(2,7)],
 '31_010_g1':[(j,'1')for j in range(1,7)]}
assert sum(map(len,targets.values()))==40
for name,pairs in targets.items():
 txt='< "work/315_'+name+'_data.sing";ideal G=std(I);ideal T;int e;poly f;\n'
 for j,f in pairs:
  txt+='for(e=1;e<=6;e++){f=('+f+')*H['+str(j)+']^e;if(reduce(f,G)==0){T=T,f;print("POWER|'+str(j)+'|'+f+'|"+string(e));break;}}if(e==7){ERROR("NO_POWER");}\n'
 txt+='T=simplify(T,2);print("COUNT|"+string(size(T)));matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("work/315_'+name+'_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;'
 Path('work/315_'+name+'_lift.sing').write_text(txt)
Path('work/315_targets.json').write_text(json.dumps(targets,indent=2)+'\n')
