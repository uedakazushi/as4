// Exact sparse kernels and optional image solves for higher determinant jets.
// Independent extension of the complete integer rank method,not an RF solve.
// 120s,2GiB,1132 rows/columns,80 kernel vectors,1m updates,2m entries.
#define main frozen_constant_reverse_unused_main
#include "first_I_constant_prefix_reverse.cpp"
#undef main
#include <tuple>
int main(int argc,char**argv){try{
 need(argc==3||argc==4,"matrix,kernels,optional RHS required");alarm(125);struct rlimit lim={2ULL<<30,2ULL<<30};need(setrlimit(RLIMIT_AS,&lim)==0,"memory gate");
 auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream in(argv[1]);size_t n,m;in>>n>>m;need(n<=1132&&n>0&&m<=1000000,"size gates");std::vector<Col>C(n);std::vector<Z>initial;std::unordered_map<uint64_t,std::unordered_set<size_t>>rows;std::vector<bool>active(n,true);size_t entries=m;
 for(size_t h=0;h<m;h++){size_t r,c;std::string s;in>>r>>c>>s;need(bool(in)&&r<n&&c<n,"cell index");Z v;need(fmpz_set_str(v.v,s.c_str(),10)==0&&!fmpz_is_zero(v.v)&&fmpz_bits(v.v)<=40000,"integer gate");need(C[c].emplace(r,std::move(v)).second,"duplicate cell");rows[r].insert(c);}
 for(auto&c:C)initial.push_back(primitive(c));std::vector<Step>steps;std::vector<Pivot>pivots;std::vector<size_t>pivotkeys;
 while(true){
  need(elapsed()<120,"120-second jet gate");bool found=false;size_t pc=0;uint64_t pr=0;std::tuple<uint64_t,long,size_t,uint64_t>best;
  for(size_t j=0;j<n;j++)if(active[j])for(auto&[r,v]:C[j]){auto score=std::make_tuple(uint64_t(C[j].size()-1)*uint64_t(rows[r].size()-1),long(fmpz_bits(v.v)),j,r);if(!found||score<best){found=true;best=score;pc=j;pr=r;}}
  if(!found)break;Col&pivot=C[pc];Z p=pivot.at(pr);auto affected=std::vector<size_t>(rows[pr].begin(),rows[pr].end());
  for(size_t j:affected){if(j==pc)continue;Col&target=C[j];Z g,p1,a1;fmpz_gcd(g.v,p.v,target.at(pr).v);fmpz_divexact(p1.v,p.v,g.v);fmpz_divexact(a1.v,target.at(pr).v,g.v);
   if(!fmpz_is_one(p1.v))for(auto&[r,c]:target)fmpz_mul(c.v,c.v,p1.v);
   for(auto&[r,c]:pivot){Z value;fmpz_mul(value.v,a1.v,c.v);auto it=target.find(r);if(it==target.end()){fmpz_neg(value.v,value.v);if(!fmpz_is_zero(value.v)){target.emplace(r,std::move(value));rows[r].insert(j);entries++;}}else{fmpz_sub(it->second.v,it->second.v,value.v);if(fmpz_is_zero(it->second.v)){target.erase(it);rows[r].erase(j);entries--;}}}
   need(!target.count(pr),"pivot survived");Z h=primitive(target);steps.push_back({j,pc,std::move(p1),std::move(a1),std::move(h)});need(steps.size()<=1000000&&entries<=2000000,"update/storage gates");for(auto&[r,c]:target)need(fmpz_bits(c.v)<=40000,"integer bit gate");
  }
  for(auto&[r,c]:pivot)rows[r].erase(pc);entries-=pivot.size();pivots.push_back({pr,std::move(pivot)});pivot.clear();active[pc]=false;pivotkeys.push_back(pc);
 }
 for(auto&c:C)need(c.empty(),"nonzero residual source");need(entries==0,"entry count");size_t k=n-pivots.size();need(k<=80,"80 kernel vector gate");std::vector<size_t>freecols,freerows;std::vector<bool>usedrows(n,false);for(auto&p:pivots)usedrows[p.row]=true;for(size_t i=0;i<n;i++){if(active[i])freecols.push_back(i);if(!usedrows[i])freerows.push_back(i);}need(freecols.size()==k&&freerows.size()==k,"kernel dimensions");
 auto reverse=[&](std::vector<std::vector<Q>>&adj){
  for(auto it=steps.rbegin();it!=steps.rend();++it)for(auto&row:adj){Q&v=row[it->target];if(fmpq_is_zero(v.v))continue;Q divided,contribution;fmpq_div_fmpz(divided.v,v.v,it->h.v);fmpq_mul_fmpz(contribution.v,divided.v,it->a1.v);fmpq_sub(row[it->pivot].v,row[it->pivot].v,contribution.v);fmpq_mul_fmpz(v.v,divided.v,it->p1.v);need(fmpz_bits(fmpq_numref(v.v))<=40000&&fmpz_bits(fmpq_denref(v.v))<=40000,"rational bit gate");}
  for(auto&row:adj)for(size_t j=0;j<n;j++)fmpq_div_fmpz(row[j].v,row[j].v,initial[j].v);
 };
 std::vector<std::vector<Q>>right(k,std::vector<Q>(n)),left(k,std::vector<Q>(n));for(size_t j=0;j<k;j++){fmpq_one(right[j][freecols[j]].v);fmpq_one(left[j][freerows[j]].v);}reverse(right);
 for(auto it=pivots.rbegin();it!=pivots.rend();++it)for(auto&lambda:left){Q dot;for(auto&[r,a]:it->col){Q term;fmpq_mul_fmpz(term.v,lambda[r].v,a.v);fmpq_add(dot.v,dot.v,term.v);}fmpq_div_fmpz(dot.v,dot.v,it->col.at(it->row).v);fmpq_sub(lambda[it->row].v,lambda[it->row].v,dot.v);}
 std::vector<std::vector<Q>>solutions;
 if(argc==4){
  std::ifstream rhsin(argv[3]);size_t rn,rk;rhsin>>rn>>rk;need(rn==n&&rk<=80,"RHS dimensions");std::vector<std::vector<Q>>rhs(rk,std::vector<Q>(n));solutions=std::vector<std::vector<Q>>(rk,std::vector<Q>(n));for(auto&row:rhs)for(auto&v:row){std::string s;rhsin>>s;need(bool(rhsin),"short RHS");v=rational(s);}
  for(size_t j=0;j<pivots.size();j++){auto&pivot=pivots[j];for(size_t h=0;h<rk;h++){Q co;fmpq_div_fmpz(co.v,rhs[h][pivot.row].v,pivot.col.at(pivot.row).v);solutions[h][pivotkeys[j]]=co;if(fmpq_is_zero(co.v))continue;for(auto&[r,a]:pivot.col){Q v;fmpq_mul_fmpz(v.v,co.v,a.v);fmpq_sub(rhs[h][r].v,rhs[h][r].v,v.v);}}}
  for(auto&row:rhs)for(auto&v:row)need(fmpq_is_zero(v.v),"RHS not in exact column image");reverse(solutions);
 }
 std::ofstream out(argv[2]);auto emit=[&](const std::vector<std::vector<Q>>&vectors){out<<"[";for(size_t h=0;h<vectors.size();h++){if(h)out<<",";out<<"[";bool first=true;for(size_t j=0;j<n;j++)if(!fmpq_is_zero(vectors[h][j].v)){if(!first)out<<",";first=false;out<<"["<<j<<",\""<<text(vectors[h][j])<<"\"]";}out<<"]";}out<<"]";};auto indices=[&](std::vector<size_t>&v){out<<"[";for(size_t j=0;j<v.size();j++){if(j)out<<",";out<<v[j];}out<<"]";};
 out<<"{\"dimension\":"<<n<<",\"rank\":"<<pivots.size()<<",\"free_columns\":";indices(freecols);out<<",\"free_rows\":";indices(freerows);out<<",\"right_kernel_vectors\":";emit(right);out<<",\"left_kernel_vectors\":";emit(left);out<<",\"particular_solution_vectors\":";emit(solutions);out<<"}\n";out.close();need(bool(out)&&elapsed()<120,"output budget");std::cout<<"PASS_EXACT_TWO_KERNELS_AND_IMAGE_SOLVES rank "<<pivots.size()<<" corank "<<k<<" seconds "<<elapsed()<<std::endl;return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
