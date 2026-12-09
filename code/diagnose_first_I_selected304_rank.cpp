#include <cstdint>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <array>
#include <stdexcept>
using U=uint32_t; const long p=1009;
struct E{long a=0,b=0;};long mod(long x){x%=p;return x<0?x+p:x;}
E add(E x,E y){return{mod(x.a+y.a),mod(x.b+y.b)};}
E mul(E x,E y){return{mod(x.a*y.a-x.b*y.b),mod(x.a*y.b+x.b*y.a-138*x.b*y.b)};}
long pw(long x,int n){long a=1;for(;n;n>>=1,x=x*x%p)if(n&1)a=a*x%p;return a;}
E inv(E x){long d=pw(mod(x.a*x.a-138*x.a*x.b+x.b*x.b),p-2);return{mod((x.a-138*x.b)*d),mod(-x.b*d)};}
U r32(std::ifstream&f){U v;f.read((char*)&v,4);if(!f)throw std::runtime_error("EOF32");return v;}
uint64_t r64(std::ifstream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("EOF64");return v;}
int main(int argc,char**argv){if(argc!=2)return 2;if(pw(878,504)!=1008)return 9;std::ifstream in(argv[1],std::ios::binary);if(r32(in)!=0x41533447)return 3;U ns=r32(in),nr=r32(in),nt=r32(in);if(ns!=304||nr!=494||nt!=2)return 4;for(U i=0;i<ns+nt;i++)r32(in);for(U i=0;i<ns;i++)r64(in);
E k{0,1},tau{43,0},ik=inv(k),s=mul(mul(add(k,{2,0}),add(mul({2,0},k),{1,0})),ik),q=mul(mul(mul(add(k,{2,0}),add(k,{2,0})),add(k,{2,0})),ik);
std::array<E,256>sp,qp,tp;sp[0]=qp[0]=tp[0]={1,0};for(int i=1;i<256;i++){sp[i]=mul(sp[i-1],s);qp[i]=mul(qp[i-1],q);tp[i]=mul(tp[i-1],tau);}std::map<U,E>cache;std::map<uint64_t,size_t>rows;
nmod_mat_t M,A;nmod_mat_init(M,2*nr,2*(ns+nt),p);nmod_mat_init(A,2*nr,2*ns,p);fmpz_t co;fmpz_init(co);
for(U col=0;col<ns+nt;col++){U count=r32(in);for(U j=0;j<count;j++){auto word=r64(in);auto it=rows.emplace(word,rows.size());size_t row=it.first->second;if(row>=nr)return 5;U terms=r32(in);E sum;for(U h=0;h<terms;h++){U ex=r32(in),len=r32(in);std::string text(len,0);in.read(text.data(),len);if(fmpz_set_str(co,text.c_str(),10))return 6;auto ptr=cache.find(ex);if(ptr==cache.end())ptr=cache.emplace(ex,mul(mul(sp[ex&255],qp[(ex>>8)&255]),tp[(ex>>16)&255])).first;sum=add(sum,mul({(long)fmpz_fdiv_ui(co,p),0},ptr->second));}
nmod_mat_entry(M,2*row,2*col)=sum.a;nmod_mat_entry(M,2*row,2*col+1)=mod(-sum.b);nmod_mat_entry(M,2*row+1,2*col)=sum.b;nmod_mat_entry(M,2*row+1,2*col+1)=mod(sum.a-138*sum.b);}
if(col%50==0)std::cout<<"columns "<<col<<std::endl;}
if(rows.size()!=nr||in.peek()!=std::char_traits<char>::eof())return 7;for(U i=0;i<2*nr;i++)for(U j=0;j<2*ns;j++)nmod_mat_entry(A,i,j)=nmod_mat_entry(M,i,j);long a=nmod_mat_rank(A),b=nmod_mat_rank(M);std::cout<<"DIAGNOSTIC_ONLY source_rank="<<a/2<<" augmented_rank="<<b/2<<" doubled_ranks="<<a<<","<<b<<std::endl;nmod_mat_t K;nmod_mat_init(K,2*ns,2*ns,p);long nullity=nmod_mat_nullspace(K,A);std::cout<<"nullity "<<nullity<<std::endl;for(long j=0;j<nullity;j++){long count=0;for(long i=0;i<2*ns;i++)if(nmod_mat_entry(K,i,j))count++;std::cout<<"kernel_support "<<j<<" "<<count<<std::endl;}nmod_mat_clear(K);nmod_mat_clear(A);nmod_mat_clear(M);fmpz_clear(co);}
