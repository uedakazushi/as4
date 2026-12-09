#include "7790_twentyone_unit_stream_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
#include <openssl/sha.h>
#include <iomanip>
#include <chrono>
#include <sys/resource.h>
struct Point{uint32_t p,k,t;std::array<uint32_t,256>kp,tp;};
std::string hashtext(const std::string&s){unsigned char h[32];SHA256((const unsigned char*)s.data(),s.size(),h);std::ostringstream o;for(auto c:h)o<<std::hex<<std::setw(2)<<std::setfill('0')<<(unsigned)c;return o.str();}
uint32_t power(uint32_t a,uint32_t n,uint32_t p){uint32_t v=1;for(;n;n>>=1,a=uint64_t(a)*a%p)if(n&1)v=uint64_t(v)*a%p;return v;}
bool prime(uint32_t p){if(p<3||p>10000)return false;for(uint32_t q=2;q*q<=p;q++)if(p%q==0)return false;return true;}
bool units(const Point&q){int64_t k=q.k,t=q.t;std::array<int64_t,21>a={k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1};for(auto x:a)if(x%q.p==0)return false;return true;}
struct Cell{uint64_t word;std::vector<uint16_t>values;};
struct Basis{uint32_t p;std::map<size_t,std::vector<uint16_t>>v;explicit Basis(uint32_t q):p(q){}
 bool add(std::vector<uint16_t>x){for(auto&[row,b]:v){auto mu=x[row];if(mu)for(size_t j=row;j<x.size();j++)x[j]=(x[j]+p-uint64_t(mu)*b[j]%p)%p;}size_t row=0;while(row<x.size()&&!x[row])row++;if(row==x.size())return false;auto inv=power(x[row],p-2,p);for(size_t j=row;j<x.size();j++)x[j]=uint64_t(x[j])*inv%p;v.emplace(row,std::move(x));return true;}
};
int main(int argc,char**argv){try{
 if(argc!=6)return 2;auto start=std::chrono::steady_clock::now();auto guard=[&](){rusage u{};getrusage(RUSAGE_SELF,&u);if(u.ru_maxrss>768*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("bounded multi-point diagnostic 768MiB 300sec");};
 std::ifstream list(argv[2],std::ios::binary);std::string literal((std::istreambuf_iterator<char>(list)),{});if(hashtext(literal)!=argv[5])throw std::runtime_error("point list whole SHA");std::istringstream spec(literal);size_t count;spec>>count;if(!spec||!count||count>24)throw std::runtime_error("bounded point count");std::vector<Point>points;std::set<std::tuple<uint32_t,uint32_t,uint32_t>>unique_points;
 for(size_t i=0;i<count;i++){Point q{};spec>>q.p>>q.k>>q.t;if(!spec||!prime(q.p)||q.k>=q.p||q.t>=q.p||!units(q)||!unique_points.emplace(q.p,q.k,q.t).second)throw std::runtime_error("prime point all S21 units and uniqueness");q.kp[0]=q.tp[0]=1;for(size_t e=1;e<256;e++){q.kp[e]=uint64_t(q.kp[e-1])*q.k%q.p;q.tp[e]=uint64_t(q.tp[e-1])*q.t%q.p;}points.push_back(q);}spec>>std::ws;if(!spec.eof())throw std::runtime_error("point list trailing data");
 std::ifstream raw(argv[1],std::ios::binary);DigestInput input(raw);if(r32(input)!=0x4153344B||r32(input)!=0)throw std::runtime_error("original AS4K integer matrix required");auto ns=r32(input),nt=r32(input);if(!ns||ns>2000||nt!=3)throw std::runtime_error("bounded source and three target counts");std::vector<std::vector<Cell>>cols;std::vector<uint32_t>keys;std::set<uint32_t>seen;std::set<uint64_t>words;uint64_t cells=0,terms=0;fmpz_t z;fmpz_init(z);
 for(size_t col=0;col<ns+nt;col++){
  auto key=r32(input),n=r32(input);if(!seen.insert(key).second||n>2000000||(col>=ns&&key!=6000+col-ns))throw std::runtime_error("original role or bounded cell count");keys.push_back(key);std::vector<Cell>column;column.reserve(n);std::set<uint64_t>column_words;
  for(size_t j=0;j<n;j++){auto word=r64(input);if(!column_words.insert(word).second)throw std::runtime_error("duplicate original word");auto nn=r32(input);if(!nn||nn>2000000||terms+nn>20000000)throw std::runtime_error("bounded original term count");terms+=nn;std::array<uint32_t,24>values{};std::set<uint32_t>exponents;
   for(size_t h=0;h<nn;h++){auto ex=r32(input);auto text=text32(input);if(ex>>16||!exponents.insert(ex).second||fmpz_set_str(z,text.c_str(),10))throw std::runtime_error("original integer term");for(size_t a=0;a<points.size();a++){auto&q=points[a];auto term=uint64_t(fmpz_fdiv_ui(z,q.p))*q.kp[ex&255]%q.p*q.tp[ex>>8]%q.p;values[a]=(values[a]+term)%q.p;}}
   Cell c{word,{}};for(size_t a=0;a<points.size();a++)c.values.push_back(values[a]);column.push_back(std::move(c));words.insert(word);cells++;if(cells>1000000)throw std::runtime_error("bounded original cells");
  }cols.push_back(std::move(column));guard();if((col+1)%200==0)std::cout<<"MULTI_GF_ORIGINAL_COLUMNS "<<col+1<<std::endl;
 }fmpz_clear(z);if(input.peek()!=std::char_traits<char>::eof()||input.finish()!=argv[4])throw std::runtime_error("whole original input SHA EOF");std::map<uint64_t,size_t>index;for(auto word:words)index.emplace(word,index.size());for(auto&col:cols)for(auto&cell:col)cell.word=index.at(cell.word);
 std::ofstream out(std::string(argv[3])+".json");out<<"{\"status\":\"DIAGNOSTIC_EXACT_FINITE_FIELD_RANKS_FULL_ORIGINAL_INTEGER_MATRIX_NO_CHAR0_CLAIM\",\"input_raw_sha256\":\""<<argv[4]<<"\",\"point_list_sha256\":\""<<argv[5]<<"\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"rows\":"<<words.size()<<",\"all_original_cells\":"<<cells<<",\"all_original_terms\":"<<terms<<",\"points\":[";size_t obstructions=0;
 for(size_t a=0;a<points.size();a++){
  auto&q=points[a];auto vector=[&](size_t j){std::vector<uint16_t>x(words.size());for(auto&cell:cols[j])x[cell.word]=cell.values[a];return x;};Basis basis(q.p);for(size_t j=0;j<ns;j++)basis.add(vector(j));auto rank=basis.v.size();std::vector<size_t>aug;for(size_t j=ns;j<ns+nt;j++){auto b=basis;b.add(vector(j));aug.push_back(b.v.size());}auto all=basis;for(size_t j=ns;j<ns+nt;j++)all.add(vector(j));if(all.v.size()>rank)obstructions++;
  if(a)out<<",";out<<"{\"p\":"<<q.p<<",\"k\":"<<q.k<<",\"tau\":"<<q.t<<",\"source_rank\":"<<rank<<",\"individual_augmented_ranks\":["<<aug[0]<<","<<aug[1]<<","<<aug[2]<<"],\"joint_augmented_rank\":"<<all.v.size()<<"}";guard();std::cout<<"MULTI_GF_POINT "<<a<<" rank "<<rank<<" augmented "<<all.v.size()<<std::endl;
 }out<<"],\"modular_rank_obstructions\":"<<obstructions<<",\"char0_membership_rank_upper_bound_or_nonmembership_proved\":false,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
