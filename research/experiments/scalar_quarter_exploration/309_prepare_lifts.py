from pathlib import Path
for name,sets,nil in [('zero0',[('u6,u4+u5,u3,u2,u0',[3]),('u1,u2,u3',[4,5,6])],[1,2]),('zero1',[('u4,u3,u2-u5,u1',[3,6]),('u5,u3,u2,u1',[5])],[1,2,4]),('p0',[('u5,u4+u6,u3,u1,u0+u2',[3]),('u1,u2,u3,u5',[4])],[1,2,5,6])]:
 cmd='< "work/309_'+name+'_data.sing";ideal G=std(I);ideal T;int h,j,k,z;poly f;ideal L;intvec hs;'
 for L,hs in sets:
  cmd+='L='+L+';hs='+','.join(map(str,hs))+';for(z=1;z<=size(hs);z++){h=hs[z];for(j=1;j<=size(L);j++){for(k=1;k<=5;k++){f=L[j]*H[h]^k;if(reduce(f,G)==0){T=T,f;print("POWER "+string(h)+"|"+string(j)+"|"+string(k));break;}}}}'
 cmd+='T=T,'+','.join('H['+str(j)+']^2'for j in nil)+';T=simplify(T,2);print("COUNT "+string(size(T)));matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){write("work/309_'+name+'_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}quit;';Path('work/309_'+name+'_lift.sing').write_text(cmd)
cmd='< "work/309_p1_data.sing";ideal T='+','.join('H['+str(j)+']^2'for j in range(1,7))+';matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){write("work/309_p1_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}quit;';Path('work/309_p1_lift.sing').write_text(cmd)
