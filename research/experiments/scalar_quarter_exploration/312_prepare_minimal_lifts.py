from pathlib import Path
for name,sets,nil in[
('x1_e0',[('u5+u6,u2-u3,u1-u3,u0,l+1',[4,5])],[1,2,3,6]),
('x1_e1',[('u5+u6,u4,u3,u2,u1-u6,u0,l+1',[2,4,5]),('u4-u5-u6,u3,u2,u1+u6,u0,(u5+u6)^2,(l-1)^2',[6])],[1,3])]:
 cmd='< "work/312_'+name+'_minimal_data.sing";ideal G=std(I);ideal T;ideal L;intvec hs;int j,k,z,h;poly f;'
 for L,hs in sets:
  cmd+='L='+L+';hs='+','.join(map(str,hs))+';for(z=1;z<=size(hs);z++){h=hs[z];for(j=1;j<=size(L);j++){for(k=1;k<=6;k++){f=L[j]*H[h]^k;if(reduce(f,G)==0){T=T,f;print("POWER "+string(h)+"|"+string(j)+"|"+string(k));break;}}}}'
 cmd+='T=T,'+','.join('H['+str(j)+']^2'for j in nil)+';T=simplify(T,2);print("COUNT "+string(size(T)));matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){write("work/312_'+name+'_minimal_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}quit;';Path('work/312_'+name+'_minimal_lift.sing').write_text(cmd)
