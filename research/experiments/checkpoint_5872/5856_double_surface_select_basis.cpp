#include <flint/nmod_mat.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
#include <unordered_map>
#include <chrono>
#include <algorithm>
#include <stdexcept>
using U=uint64_t;constexpr U P=1000000007;
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short32");return x;}U r64(std::istream&f){U x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short64");return x;}
U pw(U x,U n){U a=1;for(;n;n>>=1,x=x*x%P)if(n&1)a=a*x%P;return a;}
struct Term{uint32_t mon,co;};struct Entry{uint32_t row;std::vector<Term>terms;};
struct Mat{nmod_mat_t a;Mat(unsigned n,unsigned m){nmod_mat_init(a,n,m,P);}~Mat(){nmod_mat_clear(a);}};
int main(int argc,char**argv){try{auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};if(argc<3)return 2;std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x4153344B)throw std::runtime_error("magic");r32(f);unsigned ns=r32(f),nt=r32(f);std::vector<unsigned>keys;std::vector<std::vector<Entry>>cols;std::unordered_map<U,unsigned>rows;std::unordered_map<unsigned,unsigned>keypos;std::array<unsigned,3>degs={0,0,0};fmpz_t z;fmpz_init(z);size_t terms=0;
for(unsigned j=0;j<ns+nt;j++){unsigned key=r32(f),n=r32(f);keypos[key]=j;keys.push_back(key);std::vector<Entry>col;for(unsigned k=0;k<n;k++){U row=r64(f);if(!rows.count(row))rows[row]=rows.size();Entry e;e.row=rows.at(row);unsigned nn=r32(f);for(unsigned l=0;l<nn;l++){unsigned mon=r32(f),len=r32(f);std::string s(len,0);f.read(s.data(),len);if(!f||fmpz_set_str(z,s.c_str(),10))throw std::runtime_error("integer");e.terms.push_back({mon,(uint32_t)fmpz_fdiv_ui(z,P)});for(unsigned v=0;v<3;v++)degs[v]=std::max(degs[v],(mon>>(8*v))&255);terms++;}col.push_back(std::move(e));}cols.push_back(std::move(col));}fmpz_clear(z);
std::ifstream si(argv[2]);unsigned sn,snt,snr;si>>sn>>snt>>snr;std::vector<unsigned>selected;for(unsigned i=0;i<sn;i++){unsigned key;si>>key;selected.push_back(keypos.at(key));}std::cout<<"LOADED_FULL_RESIDUAL ns "<<ns<<" nt "<<nt<<" rows "<<rows.size()<<" terms "<<terms<<" seconds "<<elapsed()<<std::endl;
for(auto[kv,tv]:std::vector<std::pair<int,int>>{{2,9},{3,9},{5,9},{8,9},{-1,9},{2,2},{3,2},{5,2},{8,2},{-1,2},{1,9},{2,7},{3,7}}){U k=(kv+P)%P,t=(tv+P)%P,ki=pw(k,P-2);std::array<U,3>v={(k+2)%P*((2*k+1)%P)%P*ki%P,pw((k+2)%P,3)*ki%P,t};std::array<std::vector<U>,3>powers;for(unsigned j=0;j<3;j++){powers[j].assign(degs[j]+1,1);for(unsigned n=1;n<=degs[j];n++)powers[j][n]=powers[j][n-1]*v[j]%P;}Mat all(ns+nt,rows.size());for(unsigned j=0;j<ns+nt;j++)for(auto&e:cols[j]){U x=0;for(auto&term:e.terms){auto a=term.mon&255,b=(term.mon>>8)&255,c=(term.mon>>16)&255;U m=powers[0][a]*powers[1][b]%P*powers[2][c]%P;x=(x+term.co*m)%P;}nmod_mat_entry(all.a,j,e.row)=x;}
Mat src(ns,rows.size()),sel(sn,rows.size()),augsel(sn+nt,rows.size());for(unsigned j=0;j<ns;j++)for(unsigned r=0;r<rows.size();r++)nmod_mat_entry(src.a,j,r)=nmod_mat_entry(all.a,j,r);for(unsigned j=0;j<sn+nt;j++)for(unsigned r=0;r<rows.size();r++)nmod_mat_entry(augsel.a,j,r)=nmod_mat_entry(all.a,j<sn?selected[j]:ns+j-sn,r);for(unsigned j=0;j<sn;j++)for(unsigned r=0;r<rows.size();r++)nmod_mat_entry(sel.a,j,r)=nmod_mat_entry(augsel.a,j,r);

if(kv==2&&tv==9){Mat rr(sn,rows.size()),cc(rows.size(),sn);nmod_mat_set(rr.a,sel.a);nmod_mat_transpose(cc.a,sel.a);auto r=nmod_mat_rref(rr.a),rc=nmod_mat_rref(cc.a);if(r!=300||rc!=300)throw std::runtime_error("basis rank");std::vector<U>rkeys(rows.size());for(auto&[key,pos]:rows)rkeys[pos]=key;std::vector<unsigned>pcols,prows;for(int i=0;i<300;i++){unsigned j=0;while(!nmod_mat_entry(cc.a,i,j))j++;pcols.push_back(selected[j]);j=0;while(!nmod_mat_entry(rr.a,i,j))j++;prows.push_back(j);}std::ofstream out("work/5856_double_surface_basis300.json");out<<"{\"proposal_only\":true,\"prime\":"<<P<<",\"k\":2,\"tau\":9,\"source_keys\":[";for(unsigned i=0;i<300;i++)out<<(i?",":"")<<keys[pcols[i]];out<<"],\"monomial_rows\":[";for(unsigned i=0;i<300;i++)out<<(i?",":"")<<rkeys[prows[i]];out<<"]}\n";}
std::cout<<"DOUBLE_RESIDUAL_PROFILE k "<<kv<<" tau "<<tv<<" full "<<nmod_mat_rank(src.a)<<" augmented "<<nmod_mat_rank(all.a)<<" selected "<<nmod_mat_rank(sel.a)<<" selected_augmented "<<nmod_mat_rank(augsel.a)<<" seconds "<<elapsed()<<std::endl;
}
return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
