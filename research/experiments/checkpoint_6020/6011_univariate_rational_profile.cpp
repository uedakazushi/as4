#define main original_firefly_reconstruction_entry
#include "5896_conditional_reconstruct.cpp"
#undef main
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>
#include <sstream>
struct Poly{nmod_poly_t p;Poly(ulong prime){nmod_poly_init(p,prime);}~Poly(){nmod_poly_clear(p);}};
void interpolate_rational(nmod_poly_t num,nmod_poly_t den,const std::vector<ulong>&xs,const std::vector<ulong>&ys,size_t n,ulong prime){
 Poly r0(prime),r1(prime),r2(prime),t0(prime),t1(prime),t2(prime),q(prime),tmp(prime),g(prime);
 nmod_poly_product_roots_nmod_vec(r0.p,xs.data(),n);nmod_poly_interpolate_nmod_vec(r1.p,xs.data(),ys.data(),n);nmod_poly_one(t1.p);
 while(nmod_poly_degree(r1.p)>(slong)((n-1)/2)){
  if(nmod_poly_is_zero(r1.p))throw std::runtime_error("zero rational denominator");
  nmod_poly_divrem(q.p,r2.p,r0.p,r1.p);nmod_poly_mul(tmp.p,q.p,t1.p);nmod_poly_sub(t2.p,t0.p,tmp.p);
  nmod_poly_swap(r0.p,r1.p);nmod_poly_swap(r1.p,r2.p);nmod_poly_swap(t0.p,t1.p);nmod_poly_swap(t1.p,t2.p);
 }
 nmod_poly_gcd(g.p,r1.p,t1.p);nmod_poly_div(num,r1.p,g.p);nmod_poly_div(den,t1.p,g.p);if(nmod_poly_is_zero(den))throw std::runtime_error("zero rational interpolant denominator");
 ulong lead=nmod_poly_get_coeff_ui(den,nmod_poly_degree(den));nmod_poly_scalar_mul_nmod(num,num,n_invmod(lead,prime));nmod_poly_scalar_mul_nmod(den,den,n_invmod(lead,prime));
}
int main(int argc,char**argv){try{
 if(argc<6){std::cerr<<"input output.json variable0or1 fixedcoordinate subsetfile\n";return 2;}auto data=load(argv[1]);int variable=std::stoi(argv[3]);if(variable!=0&&variable!=1)throw std::runtime_error("bad variable");ulong fixed=std::stoull(argv[4]);std::ifstream ids(argv[5]);unsigned id;while(ids>>id){if(id>=data.n*data.nt)throw std::runtime_error("bad subset");subset.push_back(id);}if(subset.empty())throw std::runtime_error("empty subset");ulong prime=9223372036854775783ULL;FFInt::set_new_prime(prime);Box box(data);std::vector<ulong>xs;std::vector<std::vector<ulong>>ys(subset.size());ulong nextx=2;auto start=std::chrono::steady_clock::now();bool success=false;std::vector<std::pair<long,long>>degrees;unsigned used=0;
 for(unsigned n:{33u,65u,129u,257u,513u}){
  while(xs.size()<n+16){std::vector<FFInt>point{FFInt(variable==0?nextx:fixed),FFInt(variable==1?nextx:fixed)};try{auto value=box(point);xs.push_back(nextx);for(unsigned j=0;j<subset.size();j++)ys[j].push_back(value[j].n);}catch(const std::exception&e){std::cerr<<"SKIPPED_SINGULAR_NODE "<<nextx<<" "<<e.what()<<std::endl;}nextx++;if(nextx>2000)throw std::runtime_error("too many singular nodes");}
  bool passed=true;degrees.clear();
  for(unsigned j=0;j<subset.size();j++){
   Poly num(prime),den(prime);interpolate_rational(num.p,den.p,xs,ys[j],n,prime);long a=nmod_poly_degree(num.p),b=nmod_poly_degree(den.p);bool valid=a+b<(long)n-4;
   for(unsigned i=0;i<xs.size();i++){ulong v=nmod_poly_evaluate_nmod(num.p,xs[i]),d=nmod_poly_evaluate_nmod(den.p,xs[i]);if(!d||v!=(FFInt(ys[j][i])*FFInt(d)).n){valid=false;break;}}
   passed&=valid;degrees.emplace_back(a,b);std::cout<<"UNIVARIATE_RATIONAL_DEGREE_PROFILE "<<variable<<" fixed="<<fixed<<" n="<<n<<" output="<<subset[j]<<" num="<<a<<" den="<<b<<" holdout16="<<valid<<std::endl;
  }
  if(passed){success=true;used=n;break;}
 }
 std::ofstream out(argv[2]);out<<"{\"status\":\""<<(success?"FINITE_PRIME_LINE_RATIONAL_INTERPOLANTS_HOLDOUT_PASS_NOT_GENERIC_PROOF":"BOUND_EXHAUSTED_NO_DEGREE_CONCLUSION")<<"\",\"prime\":"<<prime<<",\"variable\":"<<variable<<",\"fixed_coordinate\":"<<fixed<<",\"interpolation_nodes\":"<<used<<",\"all_probe_nodes\":"<<xs.size()<<",\"records\":[";for(unsigned j=0;j<subset.size();j++){if(j)out<<",";out<<"{\"output_index\":"<<subset[j]<<",\"numerator_degree\":"<<degrees[j].first<<",\"denominator_degree\":"<<degrees[j].second<<"}";}out<<"],\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return success?0:3;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
