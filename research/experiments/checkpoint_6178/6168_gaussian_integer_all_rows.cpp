#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <zlib.h>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <chrono>
#include <stdexcept>
#include <cstdint>
struct Z{fmpz_t v;Z(){fmpz_init(v);}Z(const Z&a){fmpz_init_set(v,a.v);}Z(Z&&a)noexcept{fmpz_init(v);fmpz_swap(v,a.v);}Z&operator=(const Z&a){fmpz_set(v,a.v);return *this;}~Z(){fmpz_clear(v);}};
struct Q{fmpq_t v;Q(){fmpq_init(v);}Q(Q&&a)noexcept{fmpq_init(v);fmpq_swap(v,a.v);}~Q(){fmpq_clear(v);}};
struct G{Z r,i;};
uint32_t read32(std::ifstream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short u32");return x;}
uint64_t read64(std::ifstream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short u64");return x;}
std::string zs(const Z&z){char*p=fmpz_get_str(nullptr,10,z.v);std::string s(p);flint_free(p);return s;}
void gzout(gzFile f,const std::string&s){if(gzwrite(f,s.data(),s.size())!=(int)s.size())throw std::runtime_error("gzip write");}
void gaddmul(G&acc,const G&a,const G&b){fmpz_addmul(acc.r.v,a.r.v,b.r.v);fmpz_submul(acc.r.v,a.i.v,b.i.v);fmpz_addmul(acc.i.v,a.r.v,b.i.v);fmpz_addmul(acc.i.v,a.i.v,b.r.v);}
int main(int argc,char**argv){try{
 if(argc!=4)throw std::runtime_error("matrix.bin proposal(realq imagq) outputprefix");
 auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream f(argv[1],std::ios::binary);if(read32(f)!=0x41533447)throw std::runtime_error("magic");unsigned n=read32(f),nr=read32(f),nt=read32(f);if(!n||!nt||n>nr)throw std::runtime_error("dimensions");
 std::vector<uint32_t>keys;std::set<uint32_t>keyset;for(unsigned j=0;j<n+nt;j++){auto k=read32(f);if(!keyset.insert(k).second)throw std::runtime_error("duplicate source/target key");keys.push_back(k);}
 std::set<uint64_t>minor;for(unsigned j=0;j<n;j++)if(!minor.insert(read64(f)).second)throw std::runtime_error("duplicate minor row");
 std::vector<std::map<uint64_t,G>>cols(n+nt);std::set<uint64_t>rowset;
 for(unsigned j=0;j<n+nt;j++){unsigned count=read32(f);for(unsigned h=0;h<count;h++){auto row=read64(f);unsigned terms=read32(f);if(!terms||terms>2)throw std::runtime_error("Gaussian entry term count");G g;std::set<uint32_t>seen;
  for(unsigned t=0;t<terms;t++){unsigned exp=read32(f),len=read32(f);if(exp>1||!seen.insert(exp).second||!len||len>1000000)throw std::runtime_error("Gaussian coefficient exponent/length");std::string s(len,0);f.read(s.data(),len);if(!f)throw std::runtime_error("short coefficient");auto &z=exp?g.i:g.r;if(fmpz_set_str(z.v,s.c_str(),10)||fmpz_is_zero(z.v))throw std::runtime_error("invalid/zero integer coefficient");}
  if(!cols[j].emplace(row,std::move(g)).second)throw std::runtime_error("duplicate source row");rowset.insert(row);
 }}
 if(f.peek()!=std::char_traits<char>::eof()||rowset.size()!=nr)throw std::runtime_error("source row count/trailing data");for(auto row:minor)if(!rowset.count(row))throw std::runtime_error("minor row absent");
 std::map<uint64_t,std::vector<std::pair<unsigned,const G*>>>byrow;for(auto row:rowset)byrow[row];for(unsigned j=0;j<n;j++)for(auto&kv:cols[j])byrow[kv.first].emplace_back(j,&kv.second);
 std::ifstream prop(argv[2]);if(!prop)throw std::runtime_error("missing proposals");std::string prefix=argv[3];std::vector<std::string>records;
 for(unsigned target=0;target<nt;target++){std::vector<Q>qs(2*n);Z D;fmpz_one(D.v);
  for(auto&q:qs){std::string s;if(!(prop>>s)||fmpq_set_str(q.v,s.c_str(),10))throw std::runtime_error("missing/invalid rational component");fmpq_canonicalise(q.v);if(fmpz_sgn(fmpq_denref(q.v))<=0)throw std::runtime_error("nonpositive rational denominator");fmpz_lcm(D.v,D.v,fmpq_denref(q.v));}
  std::vector<G>N(n);Z fac;for(unsigned j=0;j<n;j++)for(unsigned c=0;c<2;c++){auto &z=c?N[j].i:N[j].r;auto &q=qs[2*j+c];fmpz_divexact(fac.v,D.v,fmpq_denref(q.v));fmpz_mul(z.v,fac.v,fmpq_numref(q.v));}
  Z gcd(D);for(auto&g:N){fmpz_gcd(gcd.v,gcd.v,g.r.v);fmpz_gcd(gcd.v,gcd.v,g.i.v);}if(!fmpz_is_one(gcd.v)){fmpz_divexact(D.v,D.v,gcd.v);for(auto&g:N){fmpz_divexact(g.r.v,g.r.v,gcd.v);fmpz_divexact(g.i.v,g.i.v,gcd.v);}}
  std::string literal=prefix+".target"+std::to_string(target)+".literal.json.gz";gzFile gz=gzopen(literal.c_str(),"wb3");if(!gz)throw std::runtime_error("literal open");
  gzout(gz,"{\"target_key\":"+std::to_string(keys[n+target])+",\"common_denominator\":\""+zs(D)+"\",\"cleared_gaussian_source_numerators\":[");
  for(unsigned j=0;j<n;j++)gzout(gz,(j?",":"")+std::string("[\"")+zs(N[j].r)+"\",\""+zs(N[j].i)+"\"]");
  gzout(gz,"],\"status\":\"UNVERIFIED_UNTIL_TARGET_REPORT_PASSES\"}\n");if(gzclose(gz)!=Z_OK)throw std::runtime_error("literal close");
  std::cout<<"GAUSSIAN_INTEGER_LITERAL_SAVED_BEFORE_CHECK "<<target<<" bits "<<fmpz_bits(D.v)<<" "<<seconds()<<std::endl;
  for(auto&rv:byrow){G acc;auto it=cols[n+target].find(rv.first);if(it!=cols[n+target].end()){fmpz_mul(acc.r.v,D.v,it->second.r.v);fmpz_neg(acc.r.v,acc.r.v);fmpz_mul(acc.i.v,D.v,it->second.i.v);fmpz_neg(acc.i.v,acc.i.v);}
   for(auto&term:rv.second)gaddmul(acc,N[term.first],*term.second);
   if(!fmpz_is_zero(acc.r.v)||!fmpz_is_zero(acc.i.v))throw std::runtime_error("GAUSSIAN_EXACT_IDENTITY_REJECTED target="+std::to_string(target)+" row="+std::to_string(rv.first)+" real="+zs(acc.r)+" imag="+zs(acc.i));
  }
  records.push_back("{\"target_key\":"+std::to_string(keys[n+target])+",\"all_rows_checked\":"+std::to_string(nr)+",\"literal_path\":\""+literal+"\",\"positive_integer_denominator_bits\":"+std::to_string(fmpz_bits(D.v))+"}");
  std::cout<<"PASS_GAUSSIAN_INTEGER_ALL_ROWS "<<keys[n+target]<<" "<<nr<<" "<<seconds()<<std::endl;
 }
 std::string rest;if(prop>>rest)throw std::runtime_error("extra proposal component");
 std::ofstream report(prefix+".json");report<<"{\"status\":\"PASS_EXACT_GAUSSIAN_INTEGER_ALL_SOURCE_ROWS\",\"scope\":\"Exact QQ(i) identities only. Original source binding separately required. Combined freePw columns must move LEFT before necessities; they do not vanish.\",\"source_functions_per_target\":"<<n<<",\"targets\":"<<nt<<",\"all_rows_checked\":"<<nr<<",\"records\":[";
 for(unsigned j=0;j<records.size();j++)report<<(j?",":"")<<records[j];report<<"],\"seconds\":"<<seconds()<<"}\n";if(!report)throw std::runtime_error("report write");
 std::cout<<"PASS_EXACT_GAUSSIAN_INTEGER_ALL_SOURCE_ROWS "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
