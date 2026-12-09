// Work-only extension: magic 0x4153344C records an independent minor count, possibly zero.
// Overcomplete sources are permitted; ALL supplied word rows are checked regardless of minor.
#include <flint/fmpq_mpoly.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <zlib.h>
#include <omp.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <cctype>
static fmpq_mpoly_ctx_t QC;
static fmpz_mpoly_ctx_struct* ZC;
static const char* VN[3]={"k","tau","unused"};
struct Z {fmpz_mpoly_t p;Z(){fmpz_mpoly_init(p,ZC);}Z(const Z&a){fmpz_mpoly_init(p,ZC);fmpz_mpoly_set(p,a.p,ZC);}Z(Z&&a)noexcept{fmpz_mpoly_init(p,ZC);fmpz_mpoly_swap(p,a.p,ZC);}~Z(){fmpz_mpoly_clear(p,ZC);}Z&operator=(const Z&a){fmpz_mpoly_set(p,a.p,ZC);return *this;}Z&operator=(Z&&a)noexcept{fmpz_mpoly_swap(p,a.p,ZC);return *this;}};
struct Q {fmpq_mpoly_t p;Q(){fmpq_mpoly_init(p,QC);}~Q(){fmpq_mpoly_clear(p,QC);}};
struct Rat {Z num,den;fmpq_t scalar;Rat(){fmpq_init(scalar);}~Rat(){fmpq_clear(scalar);}};
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("truncated source");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("truncated source");return v;}
Z mul(const Z&a,const Z&b){Z z;fmpz_mpoly_mul(z.p,a.p,b.p,ZC);return z;}
Z divexact(const Z&a,const Z&b){Z z;if(!fmpz_mpoly_divides(z.p,a.p,b.p,ZC))throw std::runtime_error("nonexact polynomial division");return z;}
std::string trim(std::string s){while(!s.empty()&&std::isspace((unsigned char)s.back()))s.pop_back();size_t k=0;while(k<s.size()&&std::isspace((unsigned char)s[k]))k++;return s.substr(k);}
void gztext(gzFile f,const std::string&s){size_t at=0;while(at<s.size()){unsigned n=(unsigned)std::min<size_t>(s.size()-at,1u<<28);int done=gzwrite(f,s.data()+at,n);if(done!=(int)n)throw std::runtime_error("compressed witness write failed");at+=n;}}
void gzpoly(gzFile f,const Z&p){char*ss=fmpz_mpoly_get_str_pretty(p.p,VN,ZC);gztext(f,"\"");gztext(f,ss);gztext(f,"\"");flint_free(ss);}
int main(int argc,char**argv){try{
 if(argc<5){std::cerr<<"binary proposal outprefix threads\n";return 2;}auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};int threads=std::stoi(argv[4]);if(threads<1||threads>4)throw std::runtime_error("invalid thread count");fmpq_mpoly_ctx_init(QC,3,ORD_LEX);ZC=QC->zctx;std::ifstream input(argv[1],std::ios::binary);uint32_t magic=r32(input),n=r32(input),nrows=r32(input),nt=r32(input);if((magic!=0x41533447&&magic!=0x4153344C)||!n||!nt)throw std::runtime_error("bad source header");std::vector<uint32_t>keys;std::set<uint32_t>unique;for(uint32_t j=0;j<n+nt;j++){uint32_t key=r32(input);if(!unique.insert(key).second)throw std::runtime_error("duplicate column key");keys.push_back(key);}uint32_t nminor=magic==0x4153344C?r32(input):n;if(nminor>nrows)throw std::runtime_error("minor exceeds all-row count");std::set<uint64_t>minor;for(uint32_t j=0;j<nminor;j++)if(!minor.insert(r64(input)).second)throw std::runtime_error("duplicate minor row");using Col=std::unordered_map<uint64_t,Z>;std::vector<Col>cols(n+nt);std::set<uint64_t>rowset;fmpz_t integer;fmpz_init(integer);
 for(uint32_t j=0;j<n+nt;j++){
  uint32_t count=r32(input);
  for(uint32_t k=0;k<count;k++){uint64_t row=r64(input);uint32_t terms=r32(input);Z p;for(uint32_t a=0;a<terms;a++){uint32_t packed=r32(input),length=r32(input);if(packed>>16)throw std::runtime_error("double source must depend only on k,tau");std::string co(length,0);input.read(co.data(),length);if(!input||fmpz_set_str(integer,co.c_str(),10))throw std::runtime_error("invalid integer source coefficient");ulong e[3]={packed&255,(packed>>8)&255,(packed>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(p.p,integer,e,ZC);}if((uint32_t)fmpz_mpoly_length(p.p,ZC)!=terms||!cols[j].emplace(row,std::move(p)).second)throw std::runtime_error("duplicate/zero source term or row");rowset.insert(row);}
  if(j%25==0)std::cout<<"ZZ_GLOBAL_SOURCE_COLUMN "<<j<<" "<<seconds()<<std::endl;
 }
 if(input.peek()!=std::char_traits<char>::eof()||rowset.size()!=nrows||!std::includes(rowset.begin(),rowset.end(),minor.begin(),minor.end()))throw std::runtime_error("source row set mismatch");std::vector<uint64_t>rows(rowset.begin(),rowset.end());std::unordered_map<uint64_t,size_t>ri;for(size_t i=0;i<rows.size();i++)ri[rows[i]]=i;std::vector<std::vector<std::pair<uint32_t,const Z*>>>byrow(rows.size());for(uint32_t j=0;j<n;j++)for(auto&kv:cols[j])byrow[ri.at(kv.first)].emplace_back(j,&kv.second);std::ifstream proposals(argv[2]);if(!proposals)throw std::runtime_error("missing proposals");std::string out=argv[3];std::vector<std::string>records;uint64_t parsed=0;
 for(uint32_t target=0;target<nt;target++){
  std::vector<std::unique_ptr<Rat>>functions;functions.reserve(n);fmpz_t K;fmpz_init_set_ui(K,1);
  while(functions.size()<n){std::string line;if(!std::getline(proposals,line))throw std::runtime_error("too few proposal functions");line=trim(line);if(line.empty())continue;if(line.back()==';')line.pop_back();std::string num,den;size_t split=line.find(")/(");if(split!=std::string::npos){if(line.front()!='('||line.back()!=')')throw std::runtime_error("invalid rational function wrapper");num=line.substr(1,split-1);den=line.substr(split+3,line.size()-split-4);}else{num=line;den="1";}Q a,b;if(fmpq_mpoly_set_str_pretty(a.p,num.c_str(),VN,QC)||fmpq_mpoly_set_str_pretty(b.p,den.c_str(),VN,QC)||fmpq_mpoly_is_zero(b.p,QC))throw std::runtime_error("rational polynomial parse failed");auto r=std::make_unique<Rat>();fmpz_mpoly_set(r->num.p,a.p->zpoly,ZC);fmpz_mpoly_set(r->den.p,b.p->zpoly,ZC);fmpq_div(r->scalar,a.p->content,b.p->content);fmpz_lcm(K,K,fmpq_denref(r->scalar));functions.push_back(std::move(r));parsed++;if(functions.size()%25==0)std::cout<<"ZZ_GLOBAL_PARSED_TARGET_FUNCTIONS "<<target<<" "<<functions.size()<<" "<<seconds()<<std::endl;}
  Z D;fmpz_mpoly_one(D.p,ZC);
  for(uint32_t i=0;i<n;i++){Z g;if(!fmpz_mpoly_gcd(g.p,D.p,functions[i]->den.p,ZC))throw std::runtime_error("integer polynomial gcd failed");Z q=divexact(functions[i]->den,g);D=mul(D,q);if(i%25==0)std::cout<<"ZZ_GLOBAL_COMMON_DENOMINATOR "<<target<<" "<<i<<" terms "<<fmpz_mpoly_length(D.p,ZC)<<" "<<seconds()<<std::endl;}
  std::vector<Z>cleared;cleared.reserve(n);fmpz_t scale;fmpz_init(scale);
  for(uint32_t i=0;i<n;i++){Z q=divexact(D,functions[i]->den);Z value=mul(functions[i]->num,q);fmpz_divexact(scale,K,fmpq_denref(functions[i]->scalar));fmpz_mul(scale,scale,fmpq_numref(functions[i]->scalar));fmpz_mpoly_scalar_mul_fmpz(value.p,value.p,scale,ZC);cleared.push_back(std::move(value));}functions.clear();Z denominator;fmpz_mpoly_scalar_mul_fmpz(denominator.p,D.p,K,ZC);if(fmpz_mpoly_is_zero(denominator.p,ZC))throw std::runtime_error("zero cleared denominator");std::cout<<"ZZ_GLOBAL_ALL_NUMERATORS_CLEARED "<<target<<" denominator_terms "<<fmpz_mpoly_length(denominator.p,ZC)<<" scalar_bits "<<fmpz_bits(K)<<" "<<seconds()<<std::endl;
  std::string literal=out+".target"+std::to_string(target)+".literal.json.gz";gzFile gz=gzopen(literal.c_str(),"wb3");if(!gz)throw std::runtime_error("cannot create integer witness");gztext(gz,"{\"target_key\":"+std::to_string(keys[n+target])+",\"common_denominator\":");gzpoly(gz,denominator);gztext(gz,",\"cleared_residual_source_numerators\":[");for(uint32_t j=0;j<n;j++){if(j)gztext(gz,",");gzpoly(gz,cleared[j]);}gztext(gz,"],\"status\":\"UNVERIFIED_UNTIL_TARGET_REPORT_PASSES\"}");if(gzclose(gz)!=Z_OK)throw std::runtime_error("compressed witness close failed");std::cout<<"ZZ_GLOBAL_INTEGER_WITNESS_SAVED_BEFORE_ROW_CHECK "<<target<<" "<<seconds()<<std::endl;
  std::atomic<uint32_t>passed(0);std::atomic<bool>failed(false);uint64_t badrow=0;
  #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
  for(int r=0;r<(int)rows.size();r++){
   if(failed.load())continue;uint64_t key=rows[r];Z acc,tmp;auto tcol=cols[n+target].find(key);if(tcol!=cols[n+target].end()){fmpz_mpoly_mul(acc.p,denominator.p,tcol->second.p,ZC);fmpz_mpoly_neg(acc.p,acc.p,ZC);}
   for(auto&term:byrow[r]){fmpz_mpoly_mul(tmp.p,cleared[term.first].p,term.second->p,ZC);fmpz_mpoly_add(acc.p,acc.p,tmp.p,ZC);}
   if(!fmpz_mpoly_is_zero(acc.p,ZC)){bool no=false;if(failed.compare_exchange_strong(no,true))badrow=key;}else{uint32_t done=++passed;if(done%20==0){
    #pragma omp critical
    std::cout<<"ZZ_GLOBAL_EXACT_ALLROW_PROGRESS "<<target<<" "<<done<<" / "<<nrows<<" "<<seconds()<<std::endl;
   }}
  }
  if(failed||passed!=nrows)throw std::runtime_error("ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target="+std::to_string(target)+" row="+std::to_string(badrow));slong degrees[3];fmpz_mpoly_degrees_si(degrees,denominator.p,ZC);std::string record="{\"target_key\":"+std::to_string(keys[n+target])+",\"all_rows_checked\":"+std::to_string(nrows)+",\"integer_denominator_degrees\":["+std::to_string(degrees[0])+","+std::to_string(degrees[1])+","+std::to_string(degrees[2])+"],\"literal_path\":\""+literal+"\"}";records.push_back(record);std::ofstream progress(out+".progress.json");progress<<"{\"status\":\"PARTIAL_EXACT_INTEGER_RESIDUAL_TARGETS_ONLY_NOT_ORIGINAL_SOURCE_PROOF\",\"records\":[";for(size_t j=0;j<records.size();j++)progress<<(j?",":"")<<records[j];progress<<"],\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_ZZ_GLOBAL_ALL_RESIDUAL_ROWS "<<keys[n+target]<<" "<<nrows<<" "<<seconds()<<std::endl;fmpz_clear(K);fmpz_clear(scale);
 }
 std::string rest;while(std::getline(proposals,rest))if(!trim(rest).empty())throw std::runtime_error("too many proposal functions");if(parsed!=(uint64_t)n*nt)throw std::runtime_error("function count mismatch");std::ofstream report(out+".json");report<<"{\"status\":\"PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS\",\"scope\":\"Residual identities only; fresh original source, descent, coefficient specialization and unit-prefix audit required\",\"source_functions_per_target\":"<<n<<",\"targets\":"<<nt<<",\"all_rows_checked\":"<<nrows<<",\"records\":[";for(size_t j=0;j<records.size();j++)report<<(j?",":"")<<records[j];report<<"],\"seconds\":"<<seconds()<<"}\n";std::cout<<"PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
