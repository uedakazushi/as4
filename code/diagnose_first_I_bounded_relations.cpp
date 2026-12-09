#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <array>
#include <string>
#include <chrono>
#include <stdexcept>
using U=uint32_t;using W=uint64_t;
U r32(std::ifstream&f){U x;f.read((char*)&x,4);if(!f)throw std::runtime_error("EOF32");return x;}W r64(std::ifstream&f){W x;f.read((char*)&x,8);if(!f)throw std::runtime_error("EOF64");return x;}
U power(U x,int n,U p){U a=1;for(;n;n>>=1,x=W(x)*x%p)if(n&1)a=W(a)*x%p;return a;}
struct Point{U k,t;std::array<U,256>sp,qp,tp;};struct Cell{W row;std::vector<U> values;};
int main(int argc,char**argv){try{if(argc!=6)return 2;int degree=std::stoi(argv[2]);U p=std::stoul(argv[3]);if(degree<0||degree>7)return 3;auto start=std::chrono::steady_clock::now();std::vector<std::pair<U,U>>mons;for(int d=0;d<=degree;d++)for(int a=d;a>=0;a--)mons.emplace_back(a,d-a);int B=mons.size(),N=B+3;std::vector<Point>points;
U seed=123456789;for(U h=0;points.size()<(size_t)N;h++){Point v{};seed=1664525*seed+1013904223;v.k=1+seed%(p-1);seed=1664525*seed+1013904223;v.t=1+seed%(p-1);U k=v.k,t=v.t;std::vector<int64_t>us={k,t,t-2,t-4,int64_t(k)*k-k*t+2*k+1,k-1,k+1,(k+5)*int64_t(t)-6*k+6,(5*k+1)*int64_t(t)+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1};bool ok=true;for(auto u:us)if(u%p==0)ok=false;if(!ok)continue;U ik=power(k,p-2,p),s=W(k+2)*(2*k+1)%p*ik%p,q=W(k+2)*(k+2)%p*(k+2)%p*ik%p;v.sp[0]=v.qp[0]=v.tp[0]=1;for(int e=1;e<256;e++){v.sp[e]=W(v.sp[e-1])*s%p;v.qp[e]=W(v.qp[e-1])*q%p;v.tp[e]=W(v.tp[e-1])*t%p;}points.push_back(v);}
std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x41533447)return 4;U ns=r32(f),nr=r32(f),nt=r32(f);if(ns!=304||nr!=494||nt!=2)return 5;std::vector<U>keys;for(U i=0;i<ns+nt;i++)keys.push_back(r32(f));for(U i=0;i<ns;i++)r64(f);std::map<W,U>rows;std::map<U,std::vector<U>>cache;fmpz_t co;fmpz_init(co);std::vector<std::array<int,4>>scales;
nmod_mat_t M;nmod_mat_init(M,nr*N,ns*B,p);
for(U col=0;col<ns+nt;col++){U nc=r32(f);std::vector<Cell>cells;int maxab=0,minA3B=100000,minA=100000,minC=100000;
 for(U j=0;j<nc;j++){W word=r64(f);U row=rows.emplace(word,rows.size()).first->second;if(row>=nr)throw std::runtime_error("rows");U terms=r32(f);Cell cell{row,std::vector<U>(N,0)};
 for(U q=0;q<terms;q++){U ex=r32(f),length=r32(f);std::string text(length,0);f.read(text.data(),length);if(ex>>24||fmpz_set_str(co,text.c_str(),10))return 6;int a=ex&255,b=(ex>>8)&255,c=ex>>16;maxab=std::max(maxab,a+b);minA3B=std::min(minA3B,a+3*b);minA=std::min(minA,a);minC=std::min(minC,c);auto it=cache.find(ex);if(it==cache.end()){std::vector<U>vs;for(auto&pt:points)vs.push_back(W(pt.sp[a])*pt.qp[b]%p*pt.tp[c]%p);it=cache.emplace(ex,std::move(vs)).first;}U val=fmpz_fdiv_ui(co,p);for(int h=0;h<N;h++)cell.values[h]=(cell.values[h]+W(val)*it->second[h])%p;}
 cells.push_back(std::move(cell));}
 if(col>=ns)continue;scales.push_back({maxab,minA3B,minA,minC});
 for(int h=0;h<N;h++){auto&pt=points[h];U factor=power(pt.k,maxab,p);factor=W(factor)*power(power((pt.k+2)%p,minA3B,p),p-2,p)%p;factor=W(factor)*power(power((2*pt.k+1)%p,minA,p),p-2,p)%p;factor=W(factor)*power(power(pt.t,minC,p),p-2,p)%p;
 for(int b=0;b<B;b++){U mu=W(factor)*power(pt.k,mons[b].first,p)%p*power(pt.t,mons[b].second,p)%p;for(auto&cell:cells)nmod_mat_entry(M,h*nr+cell.row,col*B+b)=W(cell.values[h])*mu%p;}}
 if(col%50==0)std::cout<<"read "<<col<<std::endl;}
 if(f.peek()!=std::char_traits<char>::eof()||rows.size()!=nr)return 7;fmpz_clear(co);std::cout<<"matrix "<<nr*N<<" x "<<ns*B<<std::endl;
nmod_mat_t K;nmod_mat_init(K,ns*B,ns*B,p);long dim=nmod_mat_nullspace(K,M);std::ofstream out(argv[4]);out<<"{\"p\":"<<p<<",\"degree\":"<<degree<<",\"nullity\":"<<dim<<",\"monomials\":[";for(int i=0;i<B;i++)out<<(i?",":"")<<"["<<mons[i].first<<","<<mons[i].second<<"]";out<<"],\"column_normalizers\":[";for(U c=0;c<ns;c++)out<<(c?",":"")<<"["<<scales[c][0]<<","<<scales[c][1]<<","<<scales[c][2]<<","<<scales[c][3]<<"]";out<<"],\"vectors\":[";for(int j=0;j<dim;j++){if(j)out<<",";out<<"[";for(U i=0;i<ns*B;i++)out<<(i?",":"")<<nmod_mat_entry(K,i,j);out<<"]";}out<<"]}\n";
std::cout<<"nullity "<<dim<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;nmod_mat_clear(K);nmod_mat_clear(M);return 0;
}catch(std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
