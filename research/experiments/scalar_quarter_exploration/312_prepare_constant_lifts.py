from pathlib import Path
sets={
'x1_one': [('u6,2*u3-u4,u1',[3],[1,1,1])],
'x1_two': [('u4,u2+2*u3+2*u5+2*u6,u1-u6',[2,3],[1,1,1])],
'x0_zero_one': [('u6,u3,u1-2*u8,u8^2,u7^2,u4^2',[6],[1,1,1,1,1,1])],
'x0_zero_two': [('u4,7*u2+6*u6+2*u7,7*u1+2*u6-4*u7,u7^2,u6^2',[6],[1,1,1,1,1])],
'e0_lm1': [('u3+u5+u6,u2-2*u5+2*u6,u1+2*u6,u0',[4,5],[1,1,1,1])]
}
nils={'x1_one':[(1,2),(2,2),(4,2),(5,2),(6,2)],'x1_two':[(1,2),(4,2),(5,2),(6,2)],'x0_zero_one':[(j,2)for j in range(1,6)],'x0_zero_two':[(1,2),(2,4),(3,4),(4,2),(5,2)],'e0_lm1':[(1,2),(2,2),(3,2),(6,2)],'x0_delta_w0':[(j,2)for j in range(1,7)],'x0_delta_w1':[(j,2)for j in range(1,7)],'e0_l0':[(j,2)for j in range(1,7)],'e1_l0':[(j,2)for j in range(1,7)]}
for name,nil in nils.items():
 cmd='< "work/312_'+name+'_data.sing";ideal G=std(I);ideal T;ideal L;intvec hs;int j,k,z,h;poly f;'
 for L,hs,es in sets.get(name,[]):
  cmd+='L='+L+';hs='+','.join(map(str,hs))+';for(z=1;z<=size(hs);z++){h=hs[z];for(j=1;j<=size(L);j++){for(k=1;k<=6;k++){f=L[j]*H[h]^k;if(reduce(f,G)==0){T=T,f;print("POWER "+string(h)+"|"+string(j)+"|"+string(k));break;}}}}'
 cmd+='T=T,'+','.join('H['+str(j)+']^'+str(e)for j,e in nil)+';T=simplify(T,2);print("COUNT "+string(size(T)));matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){write("work/312_'+name+'_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}quit;';Path('work/312_'+name+'_lift.sing').write_text(cmd)
