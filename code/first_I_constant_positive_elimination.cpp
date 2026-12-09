// Exact integer-column elimination with reverse positive SLP.
// Specializes the constant case instead of using multivariate polynomials.
// All gates are retained:120s,2GiB,828 pivots,1m entries/steps,40000bits.
#define main as4_reference_prefix_main
#include "first_I_constant_prefix_reverse.cpp"
#undef main
#include <tuple>
int main(int argc,char**argv){try{
 need(argc==3,"input andoutdir required");alarm(130);struct rlimit lim={2ULL<<30,2ULL<<30};need(setrlimit(RLIMIT_AS,&lim)==0,"memory gate");
 auto begin=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};
 std::ifstream in(argv[1],std::ios::binary);need(r32(in)==0x4153344B&&r32(in)==0,"input magic");size_t ns=r32(in),nt=r32(in);need(ns>0&&ns<=1665&&nt==1,"source/target gate");
 std::vector<Col>cols;std::vector<uint32_t>keys;std::vector<Z>initial;std::unordered_map<uint64_t,std::unordered_set<size_t>>rows;size_t entries=0;
 for(size_t j=0;j<ns+nt;++j){uint32_t key=r32(in);size_t count=r32(in);Col col;for(size_t h=0;h<count;++h){uint64_t r=r64(in);need(r32(in)==1&&r32(in)==0,"constant coefficient only");size_t len=r32(in);need(len<20000,"coefficient text gate");std::string s(len,0);in.read(s.data(),len);need(bool(in),"short coefficient");Z a;need(fmpz_set_str(a.v,s.c_str(),10)==0&&fmpz_bits(a.v)<=40000,"coefficient40000bit gate");col.emplace(r,std::move(a));}
  initial.push_back(primitive(col));for(auto&[r,a]:col)rows[r].insert(j);entries+=col.size();keys.push_back(key);cols.push_back(std::move(col));}
 need(rows.size()<=1365&&entries<=1000000,"source storage gate");std::vector<Step>steps;steps.reserve(800000);std::vector<Pivot>pivots;std::vector<uint32_t>pivotkeys;std::vector<bool>active(ns,true);std::string status;
 while(seconds()<120&&pivots.size()<828){
  if(cols[ns].empty()){status="EXACT_CONSTANT_ORIGINAL_TARGET_MEMBERSHIP";break;}
  bool found=false;size_t pc=0;uint64_t pr=0;std::tuple<uint64_t,slong,size_t,uint32_t,uint64_t>best;
  for(size_t j=0;j<ns;++j)if(active[j]&&!cols[j].empty())for(auto&[r,a]:cols[j]){slong bits=fmpz_bits(a.v);uint64_t cost=uint64_t(cols[j].size()-1)*(rows[r].size()-1);auto score=std::make_tuple(cost,bits,cols[j].size(),keys[j],r);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}
  if(!found){status="EXACT_CONSTANT_SOURCE_EXHAUSTION_WITH_TARGET_OBSTRUCTION";break;}
  Col&pivot=cols[pc];Z p=pivot.at(pr);auto affected=std::vector<size_t>(rows[pr].begin(),rows[pr].end());
  for(size_t j:affected){if(j==pc)continue;Col&c=cols[j];Z g,p1,a1;fmpz_gcd(g.v,p.v,c.at(pr).v);fmpz_divexact(p1.v,p.v,g.v);fmpz_divexact(a1.v,c.at(pr).v,g.v);if(!fmpz_is_one(p1.v))for(auto&[r,v]:c)fmpz_mul(v.v,v.v,p1.v);
   for(auto&[r,v]:pivot){Z b;fmpz_mul(b.v,a1.v,v.v);auto it=c.find(r);if(it==c.end()){fmpz_neg(b.v,b.v);if(!fmpz_is_zero(b.v)){c.emplace(r,std::move(b));rows[r].insert(j);}}else{fmpz_sub(it->second.v,it->second.v,b.v);if(fmpz_is_zero(it->second.v)){c.erase(it);rows[r].erase(j);}}}
   need(!c.count(pr),"pivot survived");Z h=primitive(c);for(auto&[r,v]:c)need(fmpz_bits(v.v)<=40000,"integer40000bit gate");steps.push_back({j,pc,std::move(p1),std::move(a1),std::move(h)});need(steps.size()<=1000000,"SLP million gate");}
  for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.push_back({pr,std::move(pivot)});pivotkeys.push_back(keys[pc]);active[pc]=false;
  if(pivots.size()%100==0)std::cout<<"EXACT_INTEGER_POSITIVE_PIVOTS "<<pivots.size()<<" targetrows "<<cols[ns].size()<<" steps "<<steps.size()<<" seconds "<<seconds()<<std::endl;
 }
 if(status.empty()&&cols[ns].empty())status="EXACT_CONSTANT_ORIGINAL_TARGET_MEMBERSHIP";
 if(status.empty())status="BOUNDED_CONSTANT_STOP_NO_MEMBERSHIP_PROOF";
 std::string folder=argv[2];
 if(status=="EXACT_CONSTANT_ORIGINAL_TARGET_MEMBERSHIP"){
  std::vector<Q>adj(ns+1);fmpq_one(adj[ns].v);
  for(auto it=steps.rbegin();it!=steps.rend();++it){Q&v=adj[it->target];if(fmpq_is_zero(v.v))continue;Q divided,co;fmpq_div_fmpz(divided.v,v.v,it->h.v);fmpq_mul_fmpz(co.v,divided.v,it->a1.v);fmpq_sub(adj[it->pivot].v,adj[it->pivot].v,co.v);fmpq_mul_fmpz(v.v,divided.v,it->p1.v);need(fmpz_bits(fmpq_numref(v.v))<=40000&&fmpz_bits(fmpq_denref(v.v))<=40000,"reverse40000bit gate");}
  Q denominator;fmpq_div_fmpz(denominator.v,adj[ns].v,initial[ns].v);need(!fmpq_is_zero(denominator.v),"target scale vanished");std::ofstream out(folder+"/original_weights.tsv");for(size_t j=0;j<ns;++j){Q v;fmpq_div_fmpz(v.v,adj[j].v,initial[j].v);fmpq_div(v.v,v.v,denominator.v);fmpq_neg(v.v,v.v);out<<keys[j]<<'\t'<<text(v)<<'\n';}out.close();need(bool(out),"weights output");
 }else if(status=="EXACT_CONSTANT_SOURCE_EXHAUSTION_WITH_TARGET_OBSTRUCTION"){
  std::unordered_map<uint64_t,Q>lambda;fmpq_one(lambda[cols[ns].begin()->first].v);
  for(auto it=pivots.rbegin();it!=pivots.rend();++it){Q dot;for(auto&[r,a]:it->col){auto q=lambda.find(r);if(q!=lambda.end()){Q term;fmpq_mul_fmpz(term.v,q->second.v,a.v);fmpq_add(dot.v,dot.v,term.v);}}fmpq_div_fmpz(dot.v,dot.v,it->col.at(it->row).v);fmpq_sub(lambda[it->row].v,lambda[it->row].v,dot.v);}
  std::ofstream out(folder+"/original_lambda.tsv");for(auto&[r,a]:lambda)if(!fmpq_is_zero(a.v))out<<r<<'\t'<<text(a)<<'\n';out.close();need(bool(out),"lambda output");}
 need(seconds()<120,"120-second whole gate");std::ofstream report(folder+"/native_status.json");report<<"{\"status\":\""<<status<<"\",\"pivots\":"<<pivots.size()<<",\"SLP_steps\":"<<steps.size()<<",\"sources\":"<<ns<<",\"seconds\":"<<seconds()<<"}\n";
 std::cout<<status<<" seconds "<<seconds()<<std::endl;return status=="BOUNDED_CONSTANT_STOP_NO_MEMBERSHIP_PROOF"?2:0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
