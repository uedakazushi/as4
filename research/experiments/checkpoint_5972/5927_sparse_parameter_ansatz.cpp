#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using U=uint32_t;using L=uint64_t;using E=std::pair<U,U>;using V=std::vector<E>;
U read(std::ifstream&f){U x;f.read((char*)&x,4);if(!f)throw std::runtime_error("input");return x;}
U power(U a,U b,U p){U z=1;for(;b;b>>=1,a=(L)a*a%p)if(b&1)z=(L)z*a%p;return z;}
int main(int argc,char**argv){if(argc!=3)return 2;auto start=std::chrono::steady_clock::now();std::ifstream f(argv[1],std::ios::binary);if(read(f)!=0x4153414E)return 3;U n=read(f),ns=read(f),nr=read(f),p=read(f);std::vector<V>pivot(n);std::vector<V>rows;rows.reserve(nr);U rank=0;size_t stored=0,operations=0;
for(U ri=0;ri<nr;ri++){U len=read(f);V row;row.reserve(len);for(U k=0;k<len;k++){U a=read(f),b=read(f);if(b)row.emplace_back(a,b);}rows.push_back(row);while(!row.empty()){U col=row[0].first,a=row[0].second;if(pivot[col].empty()){U inverse=power(a,p-2,p);for(auto&v:row)v.second=(L)v.second*inverse%p;stored+=row.size();pivot[col]=std::move(row);rank++;break;}const V&b=pivot[col];V next;next.reserve(row.size()+b.size());size_t i=1,j=1;while(i<row.size()||j<b.size()){U key,value;if(j==b.size()||(i<row.size()&&row[i].first<b[j].first)){key=row[i].first;value=row[i++].second;}else if(i==row.size()||b[j].first<row[i].first){key=b[j].first;U v=(L)a*b[j++].second%p;value=v?p-v:0;}else{key=row[i].first;U v=(L)a*b[j++].second%p;value=(row[i++].second+(L)p-v)%p;}if(value)next.emplace_back(key,value);}operations+=b.size();row.swap(next);}
if(ri%2000==0){double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();std::cout<<"ROW "<<ri<<"/"<<nr<<" RANK "<<rank<<" STORED "<<stored<<" OPS "<<operations<<" SEC "<<sec<<std::endl;if(sec>160||stored>12000000){std::cout<<"BOUNDED_MODULAR_SIZE_TIME_GUARD_NO_CONCLUSION"<<std::endl;return 4;}}}
std::vector<U>freeE;for(U j=ns;j<n;j++)if(pivot[j].empty())freeE.push_back(j);std::cout<<"MODULAR_RANK "<<rank<<" UNKNOWN "<<n<<" FREE_E "<<freeE.size()<<std::endl;
if(freeE.empty()){std::cout<<"NO_BOUNDED_MODULAR_TARGET_SYZYGY_NO_GENERIC_NONEXISTENCE_CLAIM"<<std::endl;return 0;}
std::vector<U>v(n);v[freeE[0]]=1;for(int j=n-1;j>=0;j--)if(!pivot[j].empty()){U s=0;for(size_t k=1;k<pivot[j].size();k++)s=(s+(L)pivot[j][k].second*v[pivot[j][k].first])%p;v[j]=s?p-s:0;}
for(auto&row:rows){U s=0;for(auto [j,a]:row)s=(s+(L)a*v[j])%p;if(s)throw std::runtime_error("modular witness failed");}
std::ofstream out(argv[2]);out<<p<<" "<<n<<" "<<ns<<" "<<freeE[0]<<"\n";for(U a:v)out<<a<<"\n";std::cout<<"PASS_MODULAR_BOUNDED_SYZYGY_PROPOSAL_ONLY_NOT_QQ_PROOF "<<argv[2]<<std::endl;
}
