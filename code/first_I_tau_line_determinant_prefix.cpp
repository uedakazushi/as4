// Only the selected1132 source columns,with exact determinant multipliers.
// No adaptive residual solve. Same828 completed pivots,120s/2GiB/1m updates.
#define main frozen_poly_rank_unused_main
#include "exact_univariate_polynomial_module_rank.cpp"
#undef main
#include <map>
#include <unistd.h>
#include <sys/resource.h>
static std::map<std::string,long>factors;
using Col64=std::unordered_map<uint64_t,Z>;
static void factor_record(const Z&a,long sign){
 if(fmpz_poly_degree(a.p)<=0)return;Z p;fmpz_poly_primitive_part(p.p,a.p);if(fmpz_sgn(fmpz_poly_lead(p.p))<0)fmpz_poly_neg(p.p,p.p);
 char*s=fmpz_poly_get_str(p.p);factors[std::string(s)]+=sign;flint_free(s);if(factors.size()>20000)throw std::runtime_error("factor storage gate");
}
static void primitive_record(Col64&c){
 if(c.empty())return;Z h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcd(h,a);}if(!one(h)){factor_record(h,1);for(auto&[r,a]:c)a=divexact(a,h);}
}
int main(int argc,char**argv){try{
 if(argc!=5)return 2;alarm(125);struct rlimit lim={2ULL<<30,2ULL<<30};if(setrlimit(RLIMIT_AS,&lim))return 3;
 auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream seq(argv[2]);size_t dummy,np;seq>>dummy>>np;if(np!=828)throw std::runtime_error("prefix gate");std::vector<std::pair<uint32_t,uint64_t>>piv(np);std::unordered_set<uint32_t>want;for(auto&[k,r]:piv){seq>>k>>r;want.insert(k);}
 std::ifstream selection(argv[3]);size_t nr,nt,nrows;selection>>nr>>nt>>nrows;if(nr!=304||nt!=2||nrows!=494)throw std::runtime_error("selection gate");std::vector<uint32_t>keys(nr);for(auto&k:keys){selection>>k;want.insert(k);}selection>>dummy>>dummy;std::vector<uint64_t>minorrows(nr);for(auto&r:minorrows)selection>>r;if(!selection||want.size()!=1132)throw std::runtime_error("indices gate");
 std::ifstream in(argv[1],std::ios::binary);if(r32(in)!=0x4153344B||r32(in)!=0||r32(in)!=1665||r32(in)!=3)throw std::runtime_error("original input gate");std::vector<Col64>C(1668);std::unordered_map<uint64_t,std::unordered_set<uint32_t>>rows;size_t entries=0,updates=0;std::vector<bool>active(1668,false);fmpz_t temp;fmpz_init(temp);
 for(size_t col=0;col<1668;col++){
  uint32_t key=r32(in),nn=r32(in);if(key>=1668)throw std::runtime_error("key gate");active[key]=want.count(key);
  for(size_t h=0;h<nn;h++){uint64_t row=r64(in);size_t n=r32(in);Z poly;
   for(size_t z=0;z<n;z++){uint32_t e=r32(in),len=r32(in);if(e>100||len>20000)throw std::runtime_error("polynomial input gate");std::string s(len,0);in.read(s.data(),len);if(!in)throw std::runtime_error("short coefficient");if(active[key]){if(fmpz_set_str(temp,s.c_str(),10)||fmpz_bits(temp)>40000)throw std::runtime_error("integer input gate");fmpz_poly_set_coeff_fmpz(poly.p,e,temp);}}
   if(active[key]&&nz(poly)){if(!C[key].emplace(row,std::move(poly)).second)throw std::runtime_error("duplicate row");rows[row].insert(key);entries++;}
  }
  if(active[key])primitive_record(C[key]);
 }
 for(size_t h=0;h<np;h++){
  if(seconds()>=120)throw std::runtime_error("120second prefix gate");auto[pc,pr]=piv[h];if(!active[pc]||!C[pc].count(pr))throw std::runtime_error("prescribed pivot missing");Col64&pivot=C[pc];Z p=pivot.at(pr);factor_record(p,1);auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  for(uint32_t j:affected){if(j==pc)continue;Col64&target=C[j];Z a=target.at(pr),g=gcd(p,a),p1=divexact(p,g),a1=divexact(a,g);factor_record(p1,-1);if(!one(p1))for(auto&[r,c]:target)c=mul(c,p1);
   for(auto&[r,c]:pivot){Z b=mul(c,a1);auto it=target.find(r);if(it==target.end()){fmpz_poly_neg(b.p,b.p);if(nz(b)){target.emplace(r,std::move(b));rows[r].insert(j);entries++;}}else{fmpz_poly_sub(it->second.p,it->second.p,b.p);if(!nz(it->second)){target.erase(it);rows[r].erase(j);entries--;}}}
   if(target.count(pr))throw std::runtime_error("pivot survived");primitive_record(target);updates++;if(updates>1000000||entries>2000000)throw std::runtime_error("update/storage gate");
   for(auto&[r,c]:target){if(fmpz_poly_degree(c.p)>100)throw std::runtime_error("degree100 gate");for(long e=0;e<c.p->length;e++)if(fmpz_bits(c.p->coeffs+e)>40000)throw std::runtime_error("coefficient gate");}
  }
  for(auto&[r,c]:pivot)rows[r].erase(pc);entries-=pivot.size();pivot.clear();active[pc]=false;
  if((h+1)%100==0)std::cout<<"DETERMINANT_PREFIX "<<h+1<<" updates "<<updates<<" seconds "<<seconds()<<std::endl;
 }
 std::string dir=argv[4];FILE*out=fopen((dir+"/minor.txt").c_str(),"w");if(!out)throw std::runtime_error("minor output");fprintf(out,"304\n");Z zero;
 for(uint64_t row:minorrows)for(uint32_t key:keys){auto it=C[key].find(row);fmpz_poly_fprint(out,it==C[key].end()?zero.p:it->second.p);fputc('\n',out);}fclose(out);
 std::ofstream ff(dir+"/determinant_factors.txt");for(auto&[poly,exponent]:factors)if(exponent)ff<<exponent<<" "<<poly<<"\n";ff.close();if(!ff||seconds()>=120)throw std::runtime_error("output budget");
 std::cout<<"PASS_EXACT_SELECTED_PREFIX_DETERMINANT_RATIO_UP_TO_QQ_UNIT factors "<<factors.size()<<" updates "<<updates<<" seconds "<<seconds()<<std::endl;fmpz_clear(temp);return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
