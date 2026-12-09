from pathlib import Path
# All memberships stay homogeneous and use the full original Pfaffian ideals.
for name,L,hs,zs in [('nd_one','u8,u4,2*u3-u6,u0,u2*(u5+u6)-u1*u7,u2*u6^2+2*u1*u5*u7,u1*(2*u5^2+2*u5*u6+u6^2)',[4,5,6],[1,2,3]),('nd_full','u4+u5,u0,u1,u2,u3',[1,6],[3,4]),('nd_both','',[],list(range(1,7)))]:
 cmd='< "work/302_'+name+'_data.sing";\nideal G=std(I);ideal T;int h,j,k;poly f;'
 if L:
  cmd+='ideal L='+L+';intvec hs='+','.join(map(str,hs))+';int z;for(z=1;z<=size(hs);z++){h=hs[z];for(j=1;j<=size(L);j++){for(k=1;k<=5;k++){f=L[j]*H[h]^k;if(reduce(f,G)==0){T=T,f;print("POWER "+string(h)+"|"+string(j)+"|"+string(k));break;}}}}'
 else:cmd+='int z;'
 cmd+='intvec zs='+','.join(map(str,zs))+';for(z=1;z<=size(zs);z++){h=zs[z];if(H[h]!=0){for(k=1;k<=5;k++){f=H[h]^k;if(reduce(f,G)==0){T=T,f;print("ZERO_POWER "+string(h)+"|"+string(k));break;}}}}T=simplify(T,2);print("COUNT "+string(size(T)));matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){write("work/302_'+name+'_witness.txt",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}quit;\n';Path('work/302_'+name+'_lift.sing').write_text(cmd)
