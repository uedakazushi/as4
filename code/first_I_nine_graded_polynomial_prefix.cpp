// New nine-coordinate coefficient input after proved AS threeL necessity.
// Sparse polynomial source prefix and positive pivot history,not RF solve.
// 120s/2GiB/135sources/165rows/degree100/2mterms/1mupdates/40000bits.
#define main frozen_poly_rank_unused_main
#include "exact_univariate_polynomial_module_rank.cpp"
#undef main
#include <map>
#include <unistd.h>
#include <sys/resource.h>
using Col64=std::unordered_map<uint64_t,Z>;
static std::map<std::string,long>factors;
static void record_factor(const Z&a,long exponent){
 if(fmpz_poly_degree(a.p)<=0)return;Z p;fmpz_poly_primitive_part(p.p,a.p);if(fmpz_sgn(fmpz_poly_lead(p.p))<0)fmpz_poly_neg(p.p,p.p);char*s=fmpz_poly_get_str(p.p);factors[std::string(s)]+=exponent;flint_free(s);
}
static void primitive_source(Col64&c,bool selected){
 if(c.empty())return;Z h=c.begin()->second;for(auto&[r,p]:c){if(one(h))break;h=gcd(h,p);}if(!one(h)){if(selected)record_factor(h,1);for(auto&[r,p]:c)p=divexact(p,h);}
}
int main(int argc,char**argv){try{
 if(argc!=4)return 2;alarm(125);struct rlimit lim={2ULL<<30,2ULL<<30};if(setrlimit(RLIMIT_AS,&lim))return 3;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream seq(argv[2]);size_t prime,np;seq>>prime>>np;if(!seq||np>135)throw std::runtime_error("prefix count gate");std::vector<std::pair<uint32_t,uint64_t>>piv(np);std::unordered_set<uint32_t>selected;for(auto&[c,r]:piv){seq>>c>>r;if(!seq||!selected.insert(c).second)throw std::runtime_error("source pivot uniqueness");}
 std::ifstream in(argv[1],std::ios::binary);if(r32(in)!=0x4153344B||r32(in)!=0)throw std::runtime_error("source format");size_t ns=r32(in),nt=r32(in);if(ns>135||nt!=0||np>ns)throw std::runtime_error("new source count gates");std::vector<Col64>C(ns);std::vector<bool>active(ns,false);std::unordered_map<uint64_t,std::unordered_set<size_t>>rows;size_t entries=0,updates=0,historyterms=0;fmpz_t temp;fmpz_init(temp);
 for(size_t j=0;j<ns;j++){size_t key=r32(in),nn=r32(in);if(key>=ns||active[key])throw std::runtime_error("unique original source key");active[key]=true;
  for(size_t h=0;h<nn;h++){uint64_t row=r64(in);size_t n=r32(in);Z p;
   for(size_t z=0;z<n;z++){size_t e=r32(in),len=r32(in);if(e>100||len>20000)throw std::runtime_error("input degree/text gate");std::string s(len,0);in.read(s.data(),len);if(!in||fmpz_set_str(temp,s.c_str(),10)||fmpz_bits(temp)>40000)throw std::runtime_error("integer bit gate");fmpz_poly_set_coeff_fmpz(p.p,e,temp);}
   if(nz(p)){if(!C[key].emplace(row,std::move(p)).second)throw std::runtime_error("duplicate source row");rows[row].insert(key);entries++;}
  }
  primitive_source(C[key],selected.count(key));
 }
 if(rows.size()>165||entries>2000000)throw std::runtime_error("initial size gate");std::string dir=argv[3];std::ofstream out(dir+"/pivot_history.bin",std::ios::binary);auto w32=[&](uint32_t v){out.write((char*)&v,4);};auto w64=[&](uint64_t v){out.write((char*)&v,8);};w32(0x4153464E);w32(ns);w32(np);
 for(size_t step=0;step<np;step++){
  if(seconds()>=120)throw std::runtime_error("120second source prefix gate");auto[pc,pr]=piv[step];if(pc>=ns||!active[pc]||!C[pc].count(pr))throw std::runtime_error("nonzero prescribed source pivot");Col64&pivot=C[pc];Z p=pivot.at(pr);record_factor(p,1);
  w32(pc);w64(pr);w32(pivot.size());std::vector<uint64_t>ordered;for(auto&[r,a]:pivot)ordered.push_back(r);std::sort(ordered.begin(),ordered.end());
  for(auto r:ordered){Z&a=pivot.at(r);char*s=fmpz_poly_get_str(a.p);std::string text(s);flint_free(s);w64(r);w32(text.size());out.write(text.data(),text.size());historyterms+=a.p->length;if(historyterms>2000000)throw std::runtime_error("two million history coefficient gate");}
  auto affected=std::vector<size_t>(rows[pr].begin(),rows[pr].end());
  for(auto j:affected){if(j==pc)continue;Col64&target=C[j];Z a=target.at(pr),g=gcd(p,a),p1=divexact(p,g),a1=divexact(a,g);if(selected.count(j))record_factor(p1,-1);if(!one(p1))for(auto&[r,c]:target)c=mul(c,p1);
   for(auto&[r,c]:pivot){Z value=mul(a1,c);auto it=target.find(r);if(it==target.end()){fmpz_poly_neg(value.p,value.p);if(nz(value)){target.emplace(r,std::move(value));rows[r].insert(j);entries++;}}else{fmpz_poly_sub(it->second.p,it->second.p,value.p);if(!nz(it->second)){target.erase(it);rows[r].erase(j);entries--;}}}
   if(target.count(pr))throw std::runtime_error("pivot survived");primitive_source(target,selected.count(j));updates++;if(updates>1000000||entries>2000000)throw std::runtime_error("update/storage gate");for(auto&[r,c]:target){if(fmpz_poly_degree(c.p)>100)throw std::runtime_error("parameterdegree100 gate");for(long e=0;e<c.p->length;e++)if(fmpz_bits(c.p->coeffs+e)>40000)throw std::runtime_error("coefficient40000bit gate");}
  }
  for(auto&[r,c]:pivot)rows[r].erase(pc);entries-=pivot.size();pivot.clear();active[pc]=false;
 }
 out.close();if(!out)throw std::runtime_error("history output");size_t remaining=0;for(auto&col:C)remaining+=col.size();if(remaining)throw std::runtime_error("unproved generic upper rank:nonzero residual source");
 std::ofstream ff(dir+"/minor_factors.txt");for(auto&[p,e]:factors)if(e)ff<<e<<" "<<p<<"\n";ff.close();if(!ff||seconds()>=120)throw std::runtime_error("output budget");std::ofstream rep(dir+"/native_rank.json");rep<<"{\"status\":\"EXACT_NINE_FRAME_POLYNOMIAL_SOURCE_RANK_ALL_REMAINING_COLUMNS_ZERO\",\"sources\":"<<ns<<",\"rank\":"<<np<<",\"updates\":"<<updates<<",\"history_coefficients\":"<<historyterms<<"}\n";rep.close();std::cout<<"PASS_NEW_NINE_FRAME_EXACT_POLYNOMIAL_RANK "<<np<<" seconds "<<seconds()<<std::endl;fmpz_clear(temp);return 0;
}catch(const std::exception&e){std::cerr<<"BOUNDED_SOURCE_STOP_NO_UPPER_RANK: "<<e.what()<<std::endl;return 1;}}
