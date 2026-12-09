#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>
#include <array>
#include <algorithm>
#include <chrono>
#include <stdexcept>
using U=uint32_t;using W=uint64_t;
U r32(std::ifstream&f){U v;f.read((char*)&v,4);if(!f)throw std::runtime_error("EOF32");return v;}W r64(std::ifstream&f){W v;f.read((char*)&v,8);if(!f)throw std::runtime_error("EOF64");return v;}
struct Term{U exponent;ulong coefficient;};struct Cell{U row,col;std::vector<Term> terms;};
ulong power(ulong x,ulong n,nmod_t mod){ulong v=1;for(;n;n>>=1,x=nmod_mul(x,x,mod))if(n&1)v=nmod_mul(v,x,mod);return v;}
void inverse_vandermonde(nmod_mat_t inverse,const std::vector<ulong>&pts,ulong p){nmod_mat_t V;nmod_mat_init(V,pts.size(),pts.size(),p);for(size_t i=0;i<pts.size();i++){ulong v=1;for(size_t j=0;j<pts.size();j++){nmod_mat_entry(V,i,j)=v;v=nmod_mul(v,pts[i],V->mod);}}if(!nmod_mat_inv(inverse,V))throw std::runtime_error("Vandermonde singular");nmod_mat_clear(V);}
int main(int argc,char**argv){try{if(argc!=9){std::cerr<<"matrix config H p Nk Nt output probes\n";return 2;}auto start=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};ulong p=std::stoul(argv[4]);nmod_t mod;nmod_init(&mod,p);int nk=std::stoi(argv[5]),ntau=std::stoi(argv[6]),limit=std::stoi(argv[8]);std::ifstream cfg(argv[2]);std::vector<U>bkeys(300);std::map<W,U>rows;for(auto&k:bkeys)cfg>>k;for(U i=0;i<300;i++){W v;cfg>>v;rows[v]=i;}std::vector<std::array<int,4>>scales(304);for(auto&v:scales)for(auto&a:v)cfg>>a;if(!cfg)throw std::runtime_error("config");
std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x41533447)return 3;U ns=r32(f),nr=r32(f),nt=r32(f);if(ns!=304||nr!=494||nt!=2)return 4;std::vector<U>keys(ns+nt);for(auto&k:keys)k=r32(f);for(U i=0;i<ns;i++)r64(f);std::vector<U>bc,ec;for(auto v:bkeys){auto it=std::find(keys.begin(),keys.end(),v);if(it==keys.end())return 5;bc.push_back(it-keys.begin());}for(U j=0;j<ns;j++)if(std::find(bc.begin(),bc.end(),j)==bc.end())ec.push_back(j);if(ec.size()!=4)return 6;std::vector<U>cindex(304);for(U j=0;j<300;j++)cindex[bc[j]]=j;for(U j=0;j<4;j++)cindex[ec[j]]=300+j;
fmpz_t co;fmpz_init(co);std::vector<Cell> cells;std::map<U,U> monindices;std::vector<U>monexps;size_t terms=0;for(U j=0;j<ns+nt;j++){U nc=r32(f);for(U v=0;v<nc;v++){W word=r64(f);U n=r32(f);auto it=rows.find(word);bool take=j<ns&&it!=rows.end();Cell cell{};if(take){cell.row=it->second;cell.col=cindex[j];}for(U h=0;h<n;h++){U ex=r32(f),len=r32(f);std::string s(len,0);f.read(s.data(),len);if(!take)continue;if(ex>>24||fmpz_set_str(co,s.c_str(),10))return 7;auto [mi,added]=monindices.emplace(ex,monexps.size());if(added)monexps.push_back(ex);cell.terms.push_back({mi->second,fmpz_fdiv_ui(co,p)});terms++;}if(take)cells.push_back(std::move(cell));}}
std::ifstream hf(argv[3]);U hn;hf>>hn;std::vector<Term>ht;for(U i=0;i<hn;i++){int a,b;std::string s;hf>>a>>b>>s;if(fmpz_set_str(co,s.c_str(),10))return 8;ht.push_back({U(a|(b<<8)),fmpz_fdiv_ui(co,p)});}if(!hf)return 9;
std::cout<<"loaded cells "<<cells.size()<<" terms "<<terms<<" monomials "<<monexps.size()<<" seconds "<<sec()<<std::endl;
nmod_mat_t B,R,X,Y,Ck,Kinv,Tinv,Tvalues,Coeffs;nmod_mat_init(B,300,300,p);nmod_mat_init(R,300,4,p);nmod_mat_init(X,300,4,p);nmod_mat_init(Y,nk,1200,p);nmod_mat_init(Ck,nk,1200,p);nmod_mat_init(Kinv,nk,nk,p);nmod_mat_init(Tinv,ntau,ntau,p);nmod_mat_init(Tvalues,ntau,nk*1200,p);nmod_mat_init(Coeffs,ntau,nk*1200,p);std::vector<ulong>kp(nk),tp(ntau);for(int i=0;i<nk;i++)kp[i]=1000+i;for(int i=0;i<ntau;i++)tp[i]=2000+i;inverse_vandermonde(Kinv,kp,p);inverse_vandermonde(Tinv,tp,p);
std::vector<ulong>mv(monexps.size()),factors(304);int count=0;for(int ti=0;ti<ntau;ti++){
 for(int ki=0;ki<nk;ki++){
  ulong k=kp[ki],tau=tp[ti],ik=power(k,p-2,mod),k2=nmod_add(k,2,mod),twok1=nmod_add(nmod_add(k,k,mod),1,mod),s=nmod_mul(nmod_mul(k2,twok1,mod),ik,mod),q=nmod_mul(nmod_mul(nmod_mul(k2,k2,mod),k2,mod),ik,mod);
  std::array<ulong,256>sp,qp,up,kpow;sp[0]=qp[0]=up[0]=kpow[0]=1;for(int a=1;a<256;a++){sp[a]=nmod_mul(sp[a-1],s,mod);qp[a]=nmod_mul(qp[a-1],q,mod);up[a]=nmod_mul(up[a-1],tau,mod);kpow[a]=nmod_mul(kpow[a-1],k,mod);}for(U h=0;h<monexps.size();h++){U e=monexps[h];mv[h]=nmod_mul(nmod_mul(sp[e&255],qp[(e>>8)&255],mod),up[e>>16],mod);}for(U j=0;j<304;j++){auto v=scales[j];ulong divisor=nmod_mul(nmod_mul(power(k2,v[1],mod),power(twok1,v[2],mod),mod),up[v[3]],mod);factors[cindex[j]]=nmod_mul(kpow[v[0]],power(divisor,p-2,mod),mod);}
  nmod_mat_zero(B);nmod_mat_zero(R);for(auto&cell:cells){ulong sum=0;for(auto&term:cell.terms)sum=nmod_add(sum,nmod_mul(term.coefficient,mv[term.exponent],mod),mod);sum=nmod_mul(sum,factors[cell.col],mod);if(cell.col<300)nmod_mat_entry(B,cell.row,cell.col)=sum;else nmod_mat_entry(R,cell.row,cell.col-300)=sum;}
  if(!nmod_mat_solve(X,B,R))throw std::runtime_error("minor singular at "+std::to_string(k)+","+std::to_string(tau));ulong H=0;for(auto&term:ht){U ex=term.exponent;H=nmod_add(H,nmod_mul(term.coefficient,nmod_mul(kpow[ex&255],up[ex>>8],mod),mod),mod);}for(U j=0;j<4;j++)for(U i=0;i<300;i++)nmod_mat_entry(Y,ki,j*300+i)=nmod_mul(H,nmod_mat_entry(X,i,j),mod);count++;if(count%100==0)std::cout<<"probes "<<count<<" seconds "<<sec()<<std::endl;if(limit>0&&count>=limit){std::cout<<"PROFILE_ONLY seconds "<<sec()<<std::endl;return 0;}
 }
 nmod_mat_mul(Ck,Kinv,Y);for(int a=0;a<nk;a++)for(int o=0;o<1200;o++)nmod_mat_entry(Tvalues,ti,a*1200+o)=nmod_mat_entry(Ck,a,o);
}
nmod_mat_mul(Coeffs,Tinv,Tvalues);int maxk=0,maxt=0;for(int b=0;b<ntau;b++)for(int a=0;a<nk;a++)for(int o=0;o<1200;o++)if(nmod_mat_entry(Coeffs,b,a*1200+o)){maxk=std::max(maxk,a);maxt=std::max(maxt,b);}std::cout<<"interpolated max degrees "<<maxk<<","<<maxt<<" seconds "<<sec()<<std::endl;
std::ofstream out(argv[7],std::ios::binary);U magic=0x4B45524E;out.write((char*)&magic,4);out.write((char*)&p,8);for(int n:{nk,ntau,300,4}){U value=n;out.write((char*)&value,4);}for(auto key:bkeys)out.write((char*)&key,4);for(auto col:ec)out.write((char*)&keys[col],4);for(int o=0;o<1200;o++)for(int b=0;b<ntau;b++)for(int a=0;a<nk;a++){ulong value=nmod_mat_entry(Coeffs,b,a*1200+o);out.write((char*)&value,8);}std::cout<<"INTERPOLATED_PROPOSAL_ONLY no characteristic zero proof seconds "<<sec()<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
