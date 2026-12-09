#include <flint/fmpz_mpoly.h>
#include <flint/fmpz.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
static fmpz_mpoly_ctx_t CTX;
struct Z{fmpz_mpoly_t p;Z(){fmpz_mpoly_init(p,CTX);}Z(const Z&a){fmpz_mpoly_init(p,CTX);fmpz_mpoly_set(p,a.p,CTX);}Z(Z&&a)noexcept{fmpz_mpoly_init(p,CTX);fmpz_mpoly_swap(p,a.p,CTX);}~Z(){fmpz_mpoly_clear(p,CTX);}Z&operator=(Z&&a)noexcept{fmpz_mpoly_swap(p,a.p,CTX);return *this;}};
struct Co{fmpz_t a;Co(){fmpz_init(a);}Co(Co&&v)noexcept{fmpz_init(a);fmpz_swap(a,v.a);}~Co(){fmpz_clear(a);}Co(const Co&)=delete;};struct Term{uint32_t ex;Co co;};struct Cell{uint64_t row;std::vector<Term>terms;};
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("EOF32");return v;}uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("EOF64");return v;}
int main(int argc,char**argv){try{if(argc!=5){std::cerr<<"matrix.bin witness.txt report.json threads\n";return 2;}int threads=std::stoi(argv[4]);if(threads<1||threads>4)return 3;auto start=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};fmpz_mpoly_ctx_init(CTX,2,ORD_LEX);const char*vn[2]={"k","tau"};std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x41533447)return 4;auto ns=r32(f),nr=r32(f),nt=r32(f);if(ns!=304||nr!=494||nt!=2)return 5;std::vector<uint32_t>keys(ns+nt);std::map<uint32_t,uint32_t>keyindex;for(uint32_t j=0;j<ns+nt;j++){keys[j]=r32(f);if(!keyindex.emplace(keys[j],j).second)return 6;}for(uint32_t j=0;j<ns;j++)r64(f);std::map<uint64_t,uint32_t>rows;using Entry=std::pair<uint32_t,Z>;std::vector<std::vector<Entry>>byrow(nr);std::unordered_map<uint64_t,Z>cache;Z k2,kk,twok1,tau,p0,p1,tmp,acc;fmpz_mpoly_gen(kk.p,0,CTX);fmpz_mpoly_gen(tau.p,1,CTX);fmpz_mpoly_add_ui(k2.p,kk.p,2,CTX);fmpz_mpoly_scalar_mul_ui(twok1.p,kk.p,2,CTX);fmpz_mpoly_add_ui(twok1.p,twok1.p,1,CTX);size_t rawterms=0,normalterms=0,cellsn=0;std::vector<std::array<int,4>>normalizers;
for(uint32_t col=0;col<ns+nt;col++){
 auto nc=r32(f);std::vector<Cell>cells;int m=0,B=10000,A=10000,C=10000;std::set<uint64_t>seen;
 for(uint32_t j=0;j<nc;j++){Cell cell;cell.row=r64(f);if(!seen.insert(cell.row).second)return 7;auto row=rows.emplace(cell.row,rows.size()).first->second;if(row>=nr)return 8;auto n=r32(f);for(uint32_t z=0;z<n;z++){Term term;term.ex=r32(f);auto len=r32(f);std::string s(len,0);f.read(s.data(),len);if(term.ex>>24||fmpz_set_str(term.co.a,s.c_str(),10)||fmpz_is_zero(term.co.a))return 9;if(col>=ns)continue;int a=term.ex&255,b=(term.ex>>8)&255,c=term.ex>>16;m=std::max(m,a+b);B=std::min(B,a+3*b);A=std::min(A,a);C=std::min(C,c);cell.terms.push_back(std::move(term));rawterms++;}if(col<ns)cells.push_back(std::move(cell));}
 if(col>=ns)continue;normalizers.push_back({m,B,A,C});
 for(auto&cell:cells){fmpz_mpoly_zero(acc.p,CTX);for(auto&term:cell.terms){int a=term.ex&255,b=(term.ex>>8)&255,c=term.ex>>16;int e0=m-a-b,e1=a+3*b-B,e2=a-A,e3=c-C;if(std::min({e0,e1,e2,e3})<0||std::max({e0,e1,e2,e3})>255)return 10;uint64_t e=e0|(uint64_t(e1)<<8)|(uint64_t(e2)<<16)|(uint64_t(e3)<<24);auto it=cache.find(e);if(it==cache.end()){Z z;fmpz_mpoly_pow_ui(p0.p,kk.p,e0,CTX);fmpz_mpoly_pow_ui(p1.p,k2.p,e1,CTX);fmpz_mpoly_mul(tmp.p,p0.p,p1.p,CTX);fmpz_mpoly_pow_ui(p0.p,twok1.p,e2,CTX);fmpz_mpoly_mul(p1.p,tmp.p,p0.p,CTX);fmpz_mpoly_pow_ui(p0.p,tau.p,e3,CTX);fmpz_mpoly_mul(z.p,p1.p,p0.p,CTX);it=cache.emplace(e,std::move(z)).first;}fmpz_mpoly_scalar_mul_fmpz(tmp.p,it->second.p,term.co.a,CTX);fmpz_mpoly_add(acc.p,acc.p,tmp.p,CTX);}normalterms+=fmpz_mpoly_length(acc.p,CTX);cellsn++;Z value;fmpz_mpoly_swap(value.p,acc.p,CTX);byrow[rows.at(cell.row)].emplace_back(col,std::move(value));}
 if(col%50==0)std::cout<<"normalized original source column "<<col<<" seconds "<<sec()<<std::endl;
}
if(f.peek()!=std::char_traits<char>::eof()||rows.size()!=nr)return 11;std::vector<uint64_t>words(nr);for(auto [w,r]:rows)words[r]=w;std::cout<<"exact normalized matrix terms "<<normalterms<<" cells "<<cellsn<<" raw terms "<<rawterms<<" seconds "<<sec()<<std::endl;
std::ifstream wf(argv[2]);std::string text;std::getline(wf,text);Z H;if(fmpz_mpoly_set_str_pretty(H.p,text.c_str(),vn,CTX)||fmpz_mpoly_is_zero(H.p,CTX))return 12;std::vector<std::vector<Z>>weights(4);std::vector<uint32_t>extras;Co scalar;
for(uint32_t rel=0;rel<4;rel++){weights[rel].resize(ns);uint32_t extra;std::string sc;wf>>extra>>sc;std::getline(wf,text);auto it=keyindex.find(extra);if(it==keyindex.end()||it->second>=ns||fmpz_set_str(scalar.a,sc.c_str(),10)||fmpz_is_zero(scalar.a))return 13;extras.push_back(extra);fmpz_mpoly_scalar_mul_fmpz(weights[rel][it->second].p,H.p,scalar.a,CTX);fmpz_mpoly_neg(weights[rel][it->second].p,weights[rel][it->second].p,CTX);std::set<uint32_t>used{extra};for(uint32_t j=0;j<300;j++){uint32_t key;wf>>key;std::getline(wf,text);if(!used.insert(key).second)return 14;auto at=keyindex.find(key);if(at==keyindex.end()||at->second>=ns||fmpz_mpoly_set_str_pretty(weights[rel][at->second].p,text.c_str(),vn,CTX))return 15;}}if(!wf)return 16;while(std::getline(wf,text))if(text.find_first_not_of(" \r\n\t")!=std::string::npos)return 17;
std::atomic<uint32_t>passed(0);std::atomic<bool>failed(false);uint64_t badword=0;int badrel=-1;
#pragma omp parallel for num_threads(threads) schedule(dynamic,1)
for(int i=0;i<(int)nr;i++){
 if(failed.load())continue;Z sum,prod;
 for(int rel=0;rel<4;rel++){
  fmpz_mpoly_zero(sum.p,CTX);for(auto&entry:byrow[i])if(!fmpz_mpoly_is_zero(weights[rel][entry.first].p,CTX)){fmpz_mpoly_mul(prod.p,entry.second.p,weights[rel][entry.first].p,CTX);fmpz_mpoly_add(sum.p,sum.p,prod.p,CTX);}
  if(!fmpz_mpoly_is_zero(sum.p,CTX)){bool no=false;if(failed.compare_exchange_strong(no,true)){badword=words[i];badrel=rel;}break;}
 }
 if(!failed.load()){auto done=++passed;if(done%25==0){
#pragma omp critical
 std::cout<<"all four exact relations checked rows "<<done<<" / "<<nr<<" seconds "<<sec()<<std::endl;
 }}
}
if(failed||passed!=nr)throw std::runtime_error("exact relation failed row="+std::to_string(badword)+" rel="+std::to_string(badrel));
std::ofstream report(argv[3]);report<<"{\"status\":\"PASS_FOUR_EXACT_QQ_K_TAU_SOURCE_RELATIONS\",\"source_columns\":304,\"rows\":494,\"all_rows_checked_each_relation\":494,\"relations\":4,\"normalization\":\"k^m raw(s,q,tau)/((k+2)^B(2k+1)^A tau^C)\",\"original_source_terms\":"<<rawterms<<",\"normalized_terms\":"<<normalterms<<",\"column_keys\":[";for(uint32_t j=0;j<ns;j++)report<<(j?",":"")<<keys[j];report<<"],\"normalizers\":[";for(uint32_t j=0;j<ns;j++){auto v=normalizers[j];report<<(j?",":"")<<"["<<v[0]<<","<<v[1]<<","<<v[2]<<","<<v[3]<<"]";}report<<"],\"seconds\":"<<sec()<<"}\n";std::cout<<"PASS four exact relations in ALL494 rows, seconds "<<sec()<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
