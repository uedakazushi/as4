#include "firefly/Reconstructor.hpp"
#include <flint/nmod_mat.h>
#include <flint/nmod.h>
#include <flint/ulong_extras.h>
#include <fstream>
#include <iostream>
#include <array>
#include <unordered_map>
#include <chrono>
#include <atomic>
#include <memory>
using namespace firefly;
struct Term {std::array<unsigned,9> e;std::array<unsigned,3> a;int64_t num;uint64_t den;};
struct Data {std::vector<std::array<unsigned,9>> mon;std::vector<unsigned> fr,piv,kf,kp;std::vector<std::vector<Term>> polys;std::unordered_map<uint64_t,unsigned> ix;std::vector<int> prow,fcol;};
uint64_t key(const std::array<unsigned,9>&e){uint64_t k=0;for(unsigned i=0;i<9;i++)k|=uint64_t(e[i])<<(3*i);return k;}
uint32_t rd(std::ifstream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short input");return x;}
Data load(const char*path){Data d;std::ifstream f(path,std::ios::binary);if(rd(f)!=0x41533450)throw std::runtime_error("magic");d.mon.resize(rd(f));for(auto &m:d.mon)for(auto &e:m)e=rd(f);for(auto*v:{&d.fr,&d.piv,&d.kf,&d.kp}){v->resize(rd(f));for(auto &j:*v)j=rd(f);}d.polys.resize(rd(f));for(auto&poly:d.polys){poly.resize(rd(f));for(auto&t:poly){for(auto&e:t.e)e=rd(f);for(auto&e:t.a)e=rd(f);f.read((char*)&t.num,8);f.read((char*)&t.den,8);}}for(unsigned i=0;i<d.mon.size();i++)d.ix[key(d.mon[i])]=i;d.prow.assign(495,-1);d.fcol.assign(495,-1);for(unsigned i=0;i<d.piv.size();i++)d.prow[d.piv[i]]=i;for(unsigned i=0;i<d.fr.size();i++)d.fcol[d.fr[i]]=i;return d;}
struct Mat {nmod_mat_t a;Mat(unsigned r,unsigned c,uint64_t p){nmod_mat_init(a,r,c,p);}~Mat(){nmod_mat_clear(a);}Mat(const Mat&)=delete;};
class BlackBox:public BlackBoxBase<BlackBox>{
 std::shared_ptr<const Data>d;std::shared_ptr<std::atomic<unsigned>>count;
 public:BlackBox(const Data&data):d(std::make_shared<Data>(data)),count(std::make_shared<std::atomic<unsigned>>(0)){}void prime_changed(){}
 std::vector<FFInt> operator()(const std::vector<FFInt>&v){auto start=std::chrono::steady_clock::now();uint64_t p=FFInt::p;nmod_t mod;nmod_init(&mod,p);auto add=[&](uint64_t a,uint64_t b){return nmod_add(a,b,mod);};auto sub=[&](uint64_t a,uint64_t b){return nmod_sub(a,b,mod);};auto mul=[&](uint64_t a,uint64_t b){return nmod_mul(a,b,mod);};
 std::array<std::array<uint64_t,32>,3>pw;for(int k=0;k<3;k++){pw[k][0]=1;for(int j=1;j<32;j++)pw[k][j]=mul(pw[k][j-1],v[k].n);}
 std::vector<std::vector<std::pair<std::array<unsigned,9>,uint64_t>>>eval(49);
 for(unsigned i=0;i<49;i++){std::unordered_map<uint64_t,std::pair<std::array<unsigned,9>,uint64_t>>acc;for(const auto&t:d->polys[i]){uint64_t c=t.num>=0?uint64_t(t.num)%p:nmod_neg(uint64_t(-(t.num+1))+1,mod);c=mul(c,n_invmod(t.den%p,p));for(int k=0;k<3;k++)c=mul(c,pw[k][t.a[k]]);auto&z=acc[key(t.e)];z.first=t.e;z.second=add(z.second,c);}for(auto&kv:acc)if(kv.second.second)eval[i].push_back(kv.second);}
 Mat R(717,495,p);unsigned row=0;auto put=[&](unsigned i,unsigned j,unsigned k,bool twice){for(auto&t:eval[i]){auto e=t.first;if(j<9)e[j]++;if(twice)e[k]++;unsigned col=d->ix.at(key(e));nmod_mat_entry(R.a,row,col)=add(nmod_mat_entry(R.a,row,col),t.second);}row++;};for(unsigned i=0;i<15;i++)for(unsigned j=0;j<9;j++)for(unsigned k=j;k<9;k++)put(i,j,k,true);for(unsigned i=15;i<48;i++)put(i,9,9,false);for(unsigned j=0;j<9;j++)put(48,j,9,false);if(row!=717)throw std::runtime_error("rows");long rank=nmod_mat_rref(R.a);if(rank!=480)throw std::runtime_error("rank not480");for(unsigned i=0;i<480;i++)if(nmod_mat_entry(R.a,i,d->piv[i])!=1)throw std::runtime_error("pivot changed");
 using Small=std::array<std::array<uint64_t,15>,15>;std::array<Small,8>M{};
 for(unsigned k=0;k<8;k++)for(unsigned j=0;j<15;j++){auto e=d->mon[d->fr[j]];e[k]++;e[8]--;unsigned col=d->ix.at(key(e));if(d->fcol[col]>=0)M[k][d->fcol[col]][j]=1;else{unsigned ri=d->prow[col];for(unsigned i=0;i<15;i++)M[k][i][j]=nmod_neg(nmod_mat_entry(R.a,ri,d->fr[i]),mod);}}
 Mat K(420,15,p);row=0;for(unsigned i=0;i<8;i++)for(unsigned j=0;j<i;j++)for(unsigned l=0;l<15;l++){for(unsigned k=0;k<15;k++){uint64_t c=0;for(unsigned z=0;z<15;z++)c=add(c,sub(mul(M[i][k][z],M[j][z][l]),mul(M[j][k][z],M[i][z][l])));nmod_mat_entry(K.a,row,k)=c;}row++;}if(nmod_mat_rref(K.a)!=3)throw std::runtime_error("commutator rank not3");for(unsigned i=0;i<3;i++)if(nmod_mat_entry(K.a,i,d->kp[i])!=1)throw std::runtime_error("quotient pivot changed");
 std::vector<FFInt>out;out.reserve(1152);for(unsigned k=0;k<8;k++){std::array<std::array<uint64_t,12>,12>A{};for(unsigned j=0;j<12;j++){std::array<uint64_t,15>vec{};for(unsigned l=0;l<15;l++)vec[l]=M[k][l][d->kf[j]];for(unsigned l=0;l<3;l++){uint64_t c=vec[d->kp[l]];for(unsigned z=0;z<15;z++)vec[z]=sub(vec[z],mul(c,nmod_mat_entry(K.a,l,z)));}for(unsigned i=0;i<12;i++)A[i][j]=vec[d->kf[i]];}for(unsigned i=0;i<12;i++)for(unsigned j=0;j<12;j++)out.emplace_back(A[i][j]);}
 unsigned c=++*count;if(c<=3||c%50==0)std::cerr<<"PROBE "<<c<<" p="<<p<<" seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;return out;}
 template<int N>std::vector<FFIntVec<N>>operator()(const std::vector<FFIntVec<N>>&v){std::vector<FFIntVec<N>>out(1152);for(int j=0;j<N;j++){std::vector<FFInt>w;for(const auto&a:v)w.push_back(a[j]);auto r=(*this)(w);for(unsigned i=0;i<1152;i++)out[i][j]=r[i];}return out;}
};
int main(int argc,char**argv){try{Data d=load("work/3959_M4_blackbox.bin");BlackBox bb(d);if(argc>1&&std::string(argv[1])=="probe"){FFInt::set_new_prime(1009);auto a=bb(std::vector<FFInt>{2,3,7});std::ofstream f("work/3960_probe_output.txt");for(auto&c:a)f<<c.n<<"\n";FFInt::set_new_prime(9223372036854775783ULL);bb(std::vector<FFInt>{123,456,789});std::cout<<"NATIVE_TWO_PRIME_PROBE_DONE\n";return 0;}Reconstructor<BlackBox>rec(3,2,1,bb,Reconstructor<BlackBox>::CHATTY);rec.reconstruct();auto result=rec.get_result();std::ofstream f("work/3960_reconstructed_matrices.txt");for(auto&r:result)f<<r.to_string({"x","y","t"})<<";\n";std::cout<<"RECONSTRUCTION_PROPOSAL_RETURNED "<<result.size()<<std::endl;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
