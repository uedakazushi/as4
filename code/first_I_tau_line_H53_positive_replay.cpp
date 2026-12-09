// Independent grouped polynomial multiplication of saved field weights.
// No p-adic reconstruction is used.120s/2GiB/degree64/1000rows/500sources.
#define main frozen_constant_reverse_unused_main
#include "first_I_constant_prefix_reverse.cpp"
#undef main
#include <flint/fmpz_poly.h>
struct Poly{
 fmpz_poly_t p;Poly(){fmpz_poly_init(p);}Poly(const Poly&a){fmpz_poly_init(p);fmpz_poly_set(p,a.p);}Poly(Poly&&a)noexcept{fmpz_poly_init(p);fmpz_poly_swap(p,a.p);}~Poly(){fmpz_poly_clear(p);}Poly&operator=(const Poly&a){fmpz_poly_set(p,a.p);return*this;}Poly&operator=(Poly&&a)noexcept{fmpz_poly_swap(p,a.p);return*this;}
};
using PCol=std::unordered_map<uint64_t,Poly>;
int main(int argc,char**argv){try{
 need(argc==8,"residual,field,weights,rows,target,report,mode required");alarm(125);struct rlimit lim={2ULL<<30,2ULL<<30};need(setrlimit(RLIMIT_AS,&lim)==0,"memory gate");auto begin=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};
 Poly G;FILE*gf=fopen(argv[2],"r");need(gf&&fmpz_poly_fread(gf,G.p),"field input");fclose(gf);size_t d=fmpz_poly_degree(G.p);need(d==53,"irreducible field degree53 binding");
 std::ifstream rf(argv[4]);size_t nr;rf>>nr;need(nr==537,"all537 original residual rows required");std::vector<uint64_t>rowkeys(nr);std::unordered_set<uint64_t>rowset;for(auto&r:rowkeys){rf>>r;need(bool(rf)&&rowset.insert(r).second,"unique original row");}
 std::ifstream in(argv[1],std::ios::binary);need(r32(in)==0x4153344B&&r32(in)==0,"residual format");size_t ns=r32(in),nt=r32(in);need(ns==304&&nt==2,"selected304 sources and two targets");std::vector<PCol>C(ns+nt);std::vector<uint32_t>keys(ns+nt);size_t terms=0,source_terms=0;
 for(size_t j=0;j<ns+nt;j++){
  keys[j]=r32(in);need((j<ns&&keys[j]<1665)||(j==ns&&keys[j]==1666)||(j==ns+1&&keys[j]==1667),"source/target key order");size_t nz=r32(in);
  for(size_t h=0;h<nz;h++){uint64_t row=r64(in);need(rowset.count(row),"source outside complete residual row set");size_t count=r32(in);Poly p;
   for(size_t z=0;z<count;z++){size_t e=r32(in),len=r32(in);need(e+d-1<=160&&len<20000,"source degree/text gate");std::string s(len,0);in.read(s.data(),len);Z c;need(bool(in)&&fmpz_set_str(c.v,s.c_str(),10)==0&&!fmpz_is_zero(c.v)&&fmpz_bits(c.v)<=4096,"source integer gate");fmpz_poly_set_coeff_fmpz(p.p,e,c.v);terms++;if(j<ns)source_terms++;}
   need(C[j].emplace(row,std::move(p)).second,"duplicate coefficient row");
  }
 }
 need(terms<=2000000&&source_terms<=1000000,"complete polynomial coefficient gates");uint32_t target=std::stoul(argv[5]);need(target==1666||target==1667,"actual PL1/PL2 target");size_t targetpos=ns+(target-1666);
 std::vector<Q>weights(ns*d);std::ifstream wf(argv[3]);fmpz_t D,scale;fmpz_init_set_ui(D,1);fmpz_init(scale);
 for(size_t j=0;j<ns*d;j++){size_t key;std::string s;wf>>key>>s;need(bool(wf)&&key==j,"all weight coefficients in order");weights[j]=rational(s);need(fmpz_bits(fmpq_numref(weights[j].v))<=200000&&fmpz_bits(fmpq_denref(weights[j].v))<=200000,"weight size gate");fmpz_lcm(D,D,fmpq_denref(weights[j].v));need(fmpz_bits(D)<=200000,"native common denominator200000bit gate");}
 std::vector<Poly>W(ns);Z v;
 for(size_t j=0;j<ns;j++)for(size_t a=0;a<d;a++){fmpz_divexact(scale,D,fmpq_denref(weights[j*d+a].v));fmpz_mul(v.v,scale,fmpq_numref(weights[j*d+a].v));fmpz_poly_set_coeff_fmpz(W[j].p,a,v.v);}
 std::string mode=argv[7];if(mode=="weight"){fmpz_poly_get_coeff_fmpz(v.v,W[0].p,0);fmpz_add(v.v,v.v,D);fmpz_poly_set_coeff_fmpz(W[0].p,0,v.v);}else need(mode=="positive"||mode.rfind("rhs:",0)==0,"known control mode");
 PCol residual;Poly product;
 for(size_t j=0;j<ns;j++){
  need(seconds()<120,"120second independent product budget");
  for(auto&[row,p]:C[j]){fmpz_poly_mul(product.p,p.p,W[j].p);auto&dest=residual[row];fmpz_poly_add(dest.p,dest.p,product.p);}
 }
 for(auto&[row,p]:C[targetpos]){fmpz_poly_scalar_mul_fmpz(product.p,p.p,D);auto&dest=residual[row];fmpz_poly_sub(dest.p,dest.p,product.p);}
 if(mode.rfind("rhs:",0)==0){uint64_t row=std::stoull(mode.substr(4));need(rowset.count(row),"actual nonminor control row");auto&dest=residual[row];fmpz_poly_get_coeff_fmpz(v.v,dest.p,0);fmpz_add(v.v,v.v,D);fmpz_poly_set_coeff_fmpz(dest.p,0,v.v);}
 size_t errors=0;Poly quotient,zero;
 for(auto row:rowkeys){auto it=residual.find(row);auto*p=it==residual.end()?zero.p:it->second.p;if(!fmpz_poly_divides(quotient.p,p,G.p))errors++;}
 std::cout<<"H53_EXACT_POLYNOMIAL_PRODUCTS target "<<target<<" errors "<<errors<<"/"<<nr<<" commonDenbits "<<fmpz_bits(D)<<" seconds "<<seconds()<<std::endl;
 need(errors==0,"actual nonzero original field row");need(seconds()<120,"complete replay budget");std::ofstream report(argv[6]);report<<"{\"status\":\"EXACT_H53_INTEGER_POLYNOMIAL_REPLAY_ALL_DECLARED_ROWS\",\"rows\":"<<nr<<",\"sources\":"<<ns<<",\"field_degree\":"<<d<<",\"target\":"<<target<<",\"source_integer_terms\":"<<source_terms<<",\"common_denominator_bits\":"<<fmpz_bits(D)<<",\"all_exact_field_rows_zero\":true}\n";report.close();need(bool(report),"positive report output");fmpz_clear(D);fmpz_clear(scale);return 0;
}catch(const std::exception&e){std::cerr<<"NO_POSITIVE_PROOF: "<<e.what()<<std::endl;return 1;}}
