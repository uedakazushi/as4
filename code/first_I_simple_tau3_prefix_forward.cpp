// Independent all-source integer prefix replay for a complete QQ quotient.
// No residual square solver. Same828 pivots/120s/2GiB/million updates/
// 40000bits/two-million active entries as the existing constant arithmetic.
#define main frozen_tau2_prefix_reverse_unused_main
#include "first_I_constant_prefix_reverse.cpp"
#undef main
static void w32(std::ostream&f,uint32_t x){f.write((char*)&x,4);}
static void w64(std::ostream&f,uint64_t x){f.write((char*)&x,8);}
int main(int argc,char**argv){try{
 need(argc==4,"original,prescribed828,out required");alarm(130);struct rlimit lim={2ULL<<30,2ULL<<30};need(setrlimit(RLIMIT_AS,&lim)==0,"2GiB gate");
 auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream seq(argv[2]);size_t dummy,np;seq>>dummy>>np;need(np==828,"828 prescribed pivot gate");std::vector<std::pair<uint32_t,uint64_t>>piv(np);for(auto&[k,r]:piv){seq>>k>>r;need(bool(seq)&&k<1665,"prescribed source only");}
 std::ifstream in(argv[1],std::ios::binary);need(r32(in)==0x4153344B&&r32(in)==0,"input magic");need(r32(in)==1665&&r32(in)==3,"original dimensions");std::vector<Col>C(1668);std::vector<bool>active(1668,false);std::unordered_map<uint64_t,std::unordered_set<size_t>>rows;size_t entries=0,steps=0;
 for(size_t j=0;j<1668;++j){uint32_t key=r32(in);need(key<1668&&!active[key],"unique source key");active[key]=true;size_t nz=r32(in);
  for(size_t h=0;h<nz;++h){uint64_t row=r64(in);need(r32(in)==1&&r32(in)==0,"constant coefficients required");size_t len=r32(in);need(len<20000,"integer input text gate");std::string s(len,0);in.read(s.data(),len);need(bool(in),"short coefficient");Z value;need(fmpz_set_str(value.v,s.c_str(),10)==0&&!fmpz_is_zero(value.v)&&fmpz_bits(value.v)<=40000,"nonzero integer bit gate");need(C[key].emplace(row,std::move(value)).second,"unique monomial row");}
  primitive(C[key]);for(auto&[r,c]:C[key])rows[r].insert(key);entries+=C[key].size();}
 need(entries<=2000000&&rows.size()<=1365,"initial finite storage gates");
 for(size_t h=0;h<np;++h){need(elapsed()<120,"120-second prefix replay");auto[pc,pr]=piv[h];need(active[pc]&&C[pc].count(pr),"nonzero prescribed actual pivot");Col&pivot=C[pc];Z p=pivot.at(pr);auto affected=std::vector<size_t>(rows[pr].begin(),rows[pr].end());
  for(size_t j:affected){if(j==pc)continue;need(active[j],"inactive column in row index");Col&target=C[j];Z g,p1,a1;fmpz_gcd(g.v,p.v,target.at(pr).v);fmpz_divexact(p1.v,p.v,g.v);fmpz_divexact(a1.v,target.at(pr).v,g.v);need(!fmpz_is_zero(p1.v),"invertible rational source update");
   if(!fmpz_is_one(p1.v))for(auto&[r,c]:target)fmpz_mul(c.v,c.v,p1.v);
   for(auto&[r,c]:pivot){Z value;fmpz_mul(value.v,a1.v,c.v);auto it=target.find(r);
    if(it==target.end()){fmpz_neg(value.v,value.v);if(!fmpz_is_zero(value.v)){target.emplace(r,std::move(value));rows[r].insert(j);entries++;}}
    else{fmpz_sub(it->second.v,it->second.v,value.v);if(fmpz_is_zero(it->second.v)){target.erase(it);rows[r].erase(j);entries--;}}}
   need(!target.count(pr),"pivot component survived");primitive(target);for(auto&[r,c]:target)need(fmpz_bits(c.v)<=40000,"40000-bit exact scalar gate");steps++;need(steps<=1000000&&entries<=2000000,"finite update/storage gates");}
  for(auto&[r,c]:pivot)rows[r].erase(pc);entries-=pivot.size();pivot.clear();active[pc]=false;
  if((h+1)%100==0)std::cout<<"INDEPENDENT_ORIGINAL_INTEGER_PREFIX "<<h+1<<" steps "<<steps<<" seconds "<<elapsed()<<std::endl;
 }
 size_t ns=0;for(size_t j=0;j<1665;++j)ns+=active[j];need(ns==837,"all original residual sources retained");std::ofstream out(argv[3],std::ios::binary);w32(out,0x4153344B);w32(out,0);w32(out,837);w32(out,3);
 for(size_t key=0;key<1668;++key)if(active[key]){w32(out,key);w32(out,C[key].size());std::vector<uint64_t>order;for(auto&[r,c]:C[key])order.push_back(r);std::sort(order.begin(),order.end());for(auto r:order){char*s=fmpz_get_str(nullptr,10,C[key].at(r).v);std::string text(s);flint_free(s);w64(out,r);w32(out,1);w32(out,0);w32(out,text.size());out.write(text.data(),text.size());}}
 out.close();need(bool(out)&&elapsed()<120,"complete output within finite budget");std::cout<<"PASS_ALL1665_SOURCES_AND_THREE_TARGETS_PREFIX828_EXACT "<<elapsed()<<" steps "<<steps<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
