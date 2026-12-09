// Exact rank of a weighted leading matrix;different from an RF solve.
// Sparse QQ column elimination:120s,2GiB,1m updates,2m entries,40000bits.
#define main frozen_constant_reverse_unused_main
#include "first_I_constant_prefix_reverse.cpp"
#undef main
#include <tuple>
int main(int argc,char**argv){try{
 need(argc==3,"matrix,report required");alarm(125);struct rlimit lim={2ULL<<30,2ULL<<30};need(setrlimit(RLIMIT_AS,&lim)==0,"memory gate");
 auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream in(argv[1]);size_t n,m;in>>n>>m;need(n<=1132&&n>0&&m<=1000000,"graph size gates");std::vector<Col>C(n);std::unordered_map<uint64_t,std::unordered_set<size_t>>rows;std::vector<bool>active(n,true);size_t entries=m,steps=0;
 for(size_t h=0;h<m;h++){size_t r,c;std::string s;in>>r>>c>>s;need(bool(in)&&r<n&&c<n,"cell index");Z v;need(fmpz_set_str(v.v,s.c_str(),10)==0&&!fmpz_is_zero(v.v)&&fmpz_bits(v.v)<=40000,"integer gate");need(C[c].emplace(r,std::move(v)).second,"duplicate cell");rows[r].insert(c);}
 for(auto&c:C)primitive(c);std::vector<std::pair<size_t,uint64_t>>pivots;
 while(true){
  need(elapsed()<120,"120-second rank gate");bool found=false;size_t pc=0;uint64_t pr=0;std::tuple<uint64_t,long,size_t,uint64_t>best;
  for(size_t j=0;j<n;j++)if(active[j])for(auto&[r,v]:C[j]){auto score=std::make_tuple(uint64_t(C[j].size()-1)*uint64_t(rows[r].size()-1),long(fmpz_bits(v.v)),j,r);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}
  if(!found)break;Col&pivot=C[pc];Z p=pivot.at(pr);auto affected=std::vector<size_t>(rows[pr].begin(),rows[pr].end());
  for(size_t j:affected){if(j==pc)continue;need(active[j],"inactive row index");Col&target=C[j];Z g,p1,a1;fmpz_gcd(g.v,p.v,target.at(pr).v);fmpz_divexact(p1.v,p.v,g.v);fmpz_divexact(a1.v,target.at(pr).v,g.v);
   if(!fmpz_is_one(p1.v))for(auto&[r,c]:target)fmpz_mul(c.v,c.v,p1.v);
   for(auto&[r,c]:pivot){Z value;fmpz_mul(value.v,a1.v,c.v);auto it=target.find(r);if(it==target.end()){fmpz_neg(value.v,value.v);if(!fmpz_is_zero(value.v)){target.emplace(r,std::move(value));rows[r].insert(j);entries++;}}else{fmpz_sub(it->second.v,it->second.v,value.v);if(fmpz_is_zero(it->second.v)){target.erase(it);rows[r].erase(j);entries--;}}}
   need(!target.count(pr),"pivot survived");primitive(target);for(auto&[r,c]:target)need(fmpz_bits(c.v)<=40000,"coefficient bits gate");steps++;need(steps<=1000000&&entries<=2000000,"update/storage gates");
  }
  for(auto&[r,c]:pivot)rows[r].erase(pc);entries-=pivot.size();pivot.clear();active[pc]=false;pivots.emplace_back(pc,pr);
  if(pivots.size()%100==0)std::cout<<"LEADING_MATRIX_QQ_RANK "<<pivots.size()<<" entries "<<entries<<" steps "<<steps<<" seconds "<<elapsed()<<std::endl;
 }
 for(auto&c:C)need(c.empty(),"nonzero residual source");need(entries==0,"residual entry count");
 std::ofstream out(argv[2]);out<<"{\"status\":\"EXACT_QQ_INTEGER_RANK_ALL_RESIDUAL_COLUMNS_ZERO\",\"dimension\":"<<n<<",\"rank\":"<<pivots.size()<<",\"updates\":"<<steps<<",\"pivots\":[";for(size_t j=0;j<pivots.size();j++){if(j)out<<",";out<<"["<<pivots[j].first<<","<<pivots[j].second<<"]";}out<<"]}\n";out.close();need(bool(out)&&elapsed()<120,"output budget");std::cout<<"PASS_COMPLETE_QQ_LEADING_RANK "<<pivots.size()<<" seconds "<<elapsed()<<std::endl;return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
