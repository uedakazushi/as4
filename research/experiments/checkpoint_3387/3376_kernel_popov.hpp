void canonical_kernel_popov(Mat<zz_pX>&K){
 long r=K.NumRows(),m=K.NumCols();std::vector<long> piv(r),degrees(r);
 for(long i=0;i<r;i++){long d=-1,jj=-1;for(long j=0;j<m;j++)if(deg(K[i][j])>=d&&!IsZero(K[i][j])){d=deg(K[i][j]);jj=j;}if(jj<0)throw std::runtime_error("zero kernel row");piv[i]=jj;degrees[i]=d;zz_p iv=inv(LeadCoeff(K[i][jj]));for(long j=0;j<m;j++)K[i][j]*=iv;}
 for(long i=0;i<r;i++)for(long j=0;j<i;j++)if(piv[i]==piv[j])throw std::runtime_error("kernel not weak Popov");
 long reductions=0;bool changed=true;long round=0;
 while(changed&&round++<100){changed=false;
  for(long j=0;j<r;j++)while(true){long who=-1,dd=-1,pp=-1;
   for(long i=0;i<r;i++)if(i!=j&&deg(K[j][piv[i]])>=degrees[i]){long d=deg(K[j][piv[i]]);if(d>dd||(d==dd&&piv[i]>pp)){dd=d;pp=piv[i];who=i;}}
   if(who<0)break;zz_pX q;div(q,K[j][piv[who]],K[who][piv[who]]);for(long k=0;k<m;k++)if(!IsZero(K[who][k]))K[j][k]-=q*K[who][k];changed=true;reductions++;
  }
 }
 if(changed)throw std::runtime_error("Popov nonconvergence");
 for(long i=0;i<r;i++)for(long j=0;j<r;j++)if(i!=j&&deg(K[j][piv[i]])>=degrees[i])throw std::runtime_error("Popov unreduced");
 std::vector<long>ord(r);for(long i=0;i<r;i++)ord[i]=i;std::sort(ord.begin(),ord.end(),[&](long a,long b){return piv[a]<piv[b];});Mat<zz_pX>sorted;sorted.SetDims(r,m);for(long i=0;i<r;i++)sorted[i]=K[ord[i]];K=sorted;
 std::cout<<"CANONICAL_POPOV_READY "<<r<<" reductions "<<reductions<<" rounds "<<round<<std::endl;std::cout<<"POPOV_PIVOTS";for(long i:ord)std::cout<<" "<<piv[i]<<":"<<degrees[i];std::cout<<std::endl;
}
