#include "7790_twentyone_unit_stream_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
#include <chrono>
#include <sys/resource.h>
constexpr int PP=1009,BB=138,CC=1;
int mod(long long x){x%=PP;return x<0?x+PP:x;}
struct F{int a=0,b=0;explicit operator bool()const{return a||b;}};
F add(F x,F y){return{mod(x.a+y.a),mod(x.b+y.b)};}
F neg(F x){return{mod(-x.a),mod(-x.b)};}
F mul(F x,F y){return{mod(1LL*x.a*y.a-CC*1LL*x.b*y.b),mod(1LL*x.a*y.b+1LL*x.b*y.a-BB*1LL*x.b*y.b)};}
int power(int a,int n){int o=1;for(;n;n>>=1,a=mod(1LL*a*a))if(n&1)o=mod(1LL*o*a);return o;}
F inv(F x){int n=mod(1LL*x.a*x.a-BB*1LL*x.a*x.b+CC*1LL*x.b*x.b);if(!n)throw std::runtime_error("zero field norm");int z=power(n,PP-2);F v{mod(1LL*(x.a-BB*x.b)*z),mod(-1LL*x.b*z)};auto q=mul(x,v);if(q.a!=1||q.b)throw std::runtime_error("field inverse identity");return v;}
using Vec=std::vector<F>;
struct Elimination{
 std::map<size_t,Vec> basis;std::vector<size_t>pivots;std::vector<uint32_t>sources;
 bool insert(Vec v,uint32_t key){
  for(size_t i=0;i<v.size();i++)if(v[i]){
   auto it=basis.find(i);
   if(it==basis.end()){auto a=inv(v[i]);for(size_t j=i;j<v.size();j++)v[j]=mul(a,v[j]);basis.emplace(i,std::move(v));pivots.push_back(i);sources.push_back(key);return true;}
   auto a=v[i];for(size_t j=i;j<v.size();j++)v[j]=add(v[j],neg(mul(a,it->second[j])));
  }
  return false;
 }
};
int main(int argc,char**argv){try{
 if(argc!=4)return 2;auto start=std::chrono::steady_clock::now();std::ifstream raw(argv[1],std::ios::binary);DigestInput input(raw);
 if(r32(input)!=0x4153344B||r32(input)!=0)throw std::runtime_error("requires original AS4K integer coefficient matrix");
 auto ns=r32(input),nt=r32(input);if(!ns||ns>2000||nt!=3)throw std::runtime_error("bounded source and fixed three target roles");
 std::vector<std::map<uint64_t,F>>columns;std::vector<uint32_t>keys;std::set<uint32_t>unique;std::set<uint64_t>words;uint64_t cells=0,terms=0;
 std::array<F,256>kp,tp;kp[0]=tp[0]={1,0};for(size_t i=1;i<256;i++){kp[i]=mul(kp[i-1],{0,1});tp[i]=mul(tp[i-1],{43,0});}
 fmpz_t z;fmpz_init(z);
 for(size_t col=0;col<ns+nt;col++){
  auto key=r32(input),n=r32(input);if(!unique.insert(key).second||n>2000000)throw std::runtime_error("duplicate role or unbounded cell count");
  if(col>=ns&&key!=6000+col-ns)throw std::runtime_error("three target role order");
  std::map<uint64_t,F>c;
  for(size_t j=0;j<n;j++){
   auto word=r64(input);auto nn=r32(input);if(nn>1000000)throw std::runtime_error("polynomial term bound");F a;
   for(size_t q=0;q<nn;q++){auto ex=r32(input);if(ex>>16)throw std::runtime_error("packed bivariate exponent");auto text=text32(input);if(fmpz_set_str(z,text.c_str(),10))throw std::runtime_error("integer coefficient parse");int v=fmpz_fdiv_ui(z,PP);a=add(a,mul({v,0},mul(kp[ex&255],tp[ex>>8])));terms++;}
   if(!c.emplace(word,a).second)throw std::runtime_error("duplicate monomial row");words.insert(word);cells++;
  }
  keys.push_back(key);columns.push_back(std::move(c));
  if(col%100==0)std::cout<<"ORIGINAL_QUADRATIC_FIELD_INPUT "<<col<<" cells "<<cells<<std::endl;
 }
 fmpz_clear(z);if(input.peek()!=std::char_traits<char>::eof()||input.finish()!=argv[3])throw std::runtime_error("all original input RAW SHA/EOF");
 if(words.size()>1024)throw std::runtime_error("row memory bound");
 std::vector<uint64_t>rows(words.begin(),words.end());std::map<uint64_t,size_t>index;for(size_t i=0;i<rows.size();i++)index[rows[i]]=i;
 std::vector<Vec>matrix;for(auto&c:columns){Vec v(rows.size());for(auto&[w,a]:c)v[index.at(w)]=a;matrix.push_back(std::move(v));}
 std::vector<size_t>order;for(size_t i=0;i<ns;i++)order.push_back(i);
 std::sort(order.begin(),order.end(),[&](auto a,auto b){return std::make_tuple(columns[a].size(),keys[a])<std::make_tuple(columns[b].size(),keys[b]);});
 Elimination E;for(auto i:order){E.insert(matrix[i],keys[i]);rusage u{};getrusage(RUSAGE_SELF,&u);if(u.ru_maxrss>1024*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("bounded rank diagnostic resource guard");}
 auto sourceRank=E.basis.size();std::vector<size_t>ranks;for(size_t j=0;j<nt;j++){auto B=E;B.insert(matrix[ns+j],keys[ns+j]);ranks.push_back(B.basis.size());}
 auto augmented=E;for(size_t j=0;j<nt;j++)augmented.insert(matrix[ns+j],keys[ns+j]);
 // Recheck the selected square by row elimination directly on the original entries.
 std::map<uint32_t,size_t>keyindex;for(size_t j=0;j<keys.size();j++)keyindex[keys[j]]=j;
 std::vector<Vec>square(sourceRank,Vec(sourceRank));for(size_t i=0;i<sourceRank;i++)for(size_t j=0;j<sourceRank;j++)square[i][j]=matrix[keyindex.at(E.sources[j])][E.pivots[i]];
 F det{1,0};size_t actualSquareRank=0;
 for(size_t j=0;j<sourceRank;j++){size_t pivot=j;while(pivot<sourceRank&&!square[pivot][j])pivot++;if(pivot==sourceRank)continue;if(pivot!=j){std::swap(square[pivot],square[j]);det=neg(det);}auto a=square[j][j];det=mul(det,a);auto ai=inv(a);for(size_t i=j+1;i<sourceRank;i++){auto q=mul(square[i][j],ai);for(size_t h=j;h<sourceRank;h++)square[i][h]=add(square[i][h],neg(mul(q,square[j][h])));}actualSquareRank++;}
 if(actualSquareRank!=sourceRank||!det)throw std::runtime_error("selected square failed independent row elimination");
 std::ofstream out(argv[2]);out<<"{\"status\":\"PASS_ORIGINAL_INTEGER_MATRIX_GF1009_SQUARED_RANK_SELECTOR_ONLY_NOT_CHAR0_MEMBERSHIP\",\"input_raw_sha256\":\""<<argv[3]<<"\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"rows\":"<<rows.size()<<",\"all_original_cells\":"<<cells<<",\"all_original_integer_terms\":"<<terms<<",\"p\":1009,\"field_polynomial\":[1,138,1],\"k_coordinates\":[0,1],\"tau_coordinates\":[43,0],\"source_rank\":"<<sourceRank<<",\"individual_augmented_ranks\":[";
 for(size_t i=0;i<ranks.size();i++){if(i)out<<",";out<<ranks[i];}out<<"],\"all_targets_augmented_rank\":"<<augmented.basis.size()<<",\"selected_square_rank\":"<<actualSquareRank<<",\"selected_square_determinant\":["<<det.a<<","<<det.b<<"],\"selected_source_keys\":[";
 for(size_t i=0;i<E.sources.size();i++){if(i)out<<",";out<<E.sources[i];}out<<"],\"selected_monomial_rows\":[";
 for(size_t i=0;i<E.pivots.size();i++){if(i)out<<",";out<<rows[E.pivots[i]];}out<<"],\"char0_membership_or_rank_upper_bound_proved\":false,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";
 std::cout<<"ORIGINAL_GF_QUADRATIC_RANK "<<sourceRank<<" AUG "<<augmented.basis.size()<<" SQUARE "<<actualSquareRank<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
