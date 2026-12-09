// A different algorithm:unimodular QQ[tau] row/column operations.
// No nonconstant polynomial is inverted.120s/2GiB/degree100/2mcoeffs.
#define main frozen_constant_reverse_unused_main
#include "first_I_constant_prefix_reverse.cpp"
#undef main
#include <flint/fmpq_poly.h>
#include <tuple>
struct P{
 fmpq_poly_t p;P(){fmpq_poly_init(p);}P(const P&a){fmpq_poly_init(p);fmpq_poly_set(p,a.p);}P(P&&a)noexcept{fmpq_poly_init(p);fmpq_poly_swap(p,a.p);}~P(){fmpq_poly_clear(p);}P&operator=(const P&a){fmpq_poly_set(p,a.p);return*this;}P&operator=(P&&a)noexcept{fmpq_poly_swap(p,a.p);return*this;}
};
using Mat=std::vector<std::vector<P>>;
static void bounded(const P&a){need(fmpq_poly_degree(a.p)<=100,"parameterdegree100 gate");need(fmpz_bits(a.p->den)<=40000,"denominator40000bit gate");for(long j=0;j<a.p->length;j++)need(fmpz_bits(a.p->coeffs+j)<=40000,"numerator40000bit gate");}
static bool nonzero(const P&a){return!fmpq_poly_is_zero(a.p);}
static void change(P&dest,const P&q,const P&source,bool add=false){P product;fmpq_poly_mul(product.p,q.p,source.p);if(add)fmpq_poly_add(dest.p,dest.p,product.p);else fmpq_poly_sub(dest.p,dest.p,product.p);bounded(dest);}
static void scale(P&dest,const P&q){fmpq_poly_mul(dest.p,dest.p,q.p);bounded(dest);}
static Mat identity(size_t n){Mat I(n,std::vector<P>(n));for(size_t j=0;j<n;j++)fmpq_poly_one(I[j][j].p);return I;}
static void emit_poly(std::ostream&out,const P&p){out<<"[";Q c;for(long j=0;j<p.p->length;j++){if(j)out<<",";fmpq_poly_get_coeff_fmpq(c.v,p.p,j);out<<"\""<<text(c)<<"\"";}out<<"]";}
static void emit_matrix(std::ostream&out,const Mat&M,size_t columns){out<<"{\"rows\":"<<M.size()<<",\"cols\":"<<columns<<",\"nonzero_entries\":[";bool first=true;for(size_t i=0;i<M.size();i++)for(size_t j=0;j<columns;j++)if(nonzero(M[i][j])){if(!first)out<<",";first=false;out<<"["<<i<<","<<j<<",";emit_poly(out,M[i][j]);out<<"]";}out<<"]}";}
int main(int argc,char**argv){try{
 need(argc==4,"source,allrows,output required");alarm(125);struct rlimit lim={2ULL<<30,2ULL<<30};need(setrlimit(RLIMIT_AS,&lim)==0,"memory gate");auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 std::ifstream rf(argv[2]);size_t m;rf>>m;need(m>0&&m<=165,"ambient row gate");std::unordered_map<uint64_t,size_t>positions;for(size_t j=0;j<m;j++){uint64_t r;rf>>r;need(bool(rf)&&positions.emplace(r,j).second,"unique full monomial rows");}
 std::ifstream in(argv[1],std::ios::binary);need(r32(in)==0x4153344B&&r32(in)==0,"integer polynomial input");size_t n=r32(in),nt=r32(in);need(n>0&&n<=135&&nt==0,"new source gate");Mat M(m,std::vector<P>(n));std::vector<bool>seen(n,false);size_t inputterms=0;Q value;
 for(size_t j=0;j<n;j++){size_t key=r32(in),nn=r32(in);need(key<n&&!seen[key],"unique source column");seen[key]=true;std::unordered_set<uint64_t>used;
  for(size_t h=0;h<nn;h++){uint64_t row=r64(in);need(positions.count(row)&&used.insert(row).second,"actual monomial row");size_t count=r32(in);auto&p=M[positions.at(row)][key];
   for(size_t z=0;z<count;z++){size_t e=r32(in),len=r32(in);need(e<=100&&len<20000,"inputdegree/text gate");std::string s(len,0);in.read(s.data(),len);need(bool(in)&&fmpq_set_str(value.v,s.c_str(),10)==0,"integer coefficient text");fmpq_canonicalise(value.v);need(fmpz_is_one(fmpq_denref(value.v)),"original integer coefficient");fmpq_poly_set_coeff_fmpq(p.p,e,value.v);inputterms++;}
   bounded(p);
  }
 }
 need(inputterms<=2000000,"input coefficient gate");Mat original=M,U=identity(m),Ui=identity(m),V=identity(n);size_t operations=0;
 auto gate=[&](){need(seconds()<120&&++operations<=1000000,"time/operation gate");};
 auto storage=[&](){size_t terms=0;for(auto A:{&M,&U,&Ui,&V})for(auto&row:*A)for(auto&p:row){bounded(p);terms+=p.p->length;need(terms<=2000000,"two million module coefficients");}};
 auto swaprow=[&](size_t a,size_t b){if(a==b)return;std::swap(M[a],M[b]);std::swap(U[a],U[b]);for(size_t j=0;j<m;j++)std::swap(Ui[j][a],Ui[j][b]);gate();};
 auto swapcol=[&](size_t a,size_t b){if(a==b)return;for(size_t j=0;j<m;j++)std::swap(M[j][a],M[j][b]);for(size_t j=0;j<n;j++)std::swap(V[j][a],V[j][b]);gate();};
 auto rowop=[&](size_t a,size_t b,const P&q){for(size_t j=0;j<n;j++)change(M[a][j],q,M[b][j]);for(size_t j=0;j<m;j++)change(U[a][j],q,U[b][j]);for(size_t j=0;j<m;j++)change(Ui[j][b],q,Ui[j][a],true);gate();};
 auto colop=[&](size_t a,size_t b,const P&q){for(size_t j=0;j<m;j++)change(M[j][a],q,M[j][b]);for(size_t j=0;j<n;j++)change(V[j][a],q,V[j][b]);gate();};
 size_t rank=0;std::vector<P>diagonal;
 for(size_t k=0;k<std::min(m,n);k++){
  bool found=false;size_t a=0,b=0;std::tuple<long,size_t,size_t>best;
  for(size_t i=k;i<m;i++)for(size_t j=k;j<n;j++)if(nonzero(M[i][j])){auto score=std::make_tuple(fmpq_poly_degree(M[i][j].p),i,j);if(!found||score<best){found=true;best=score;a=i;b=j;}}
  if(!found)break;swaprow(k,a);swapcol(k,b);
  while(true){
   bool restart=false;
   for(size_t i=k+1;i<m;i++)if(nonzero(M[i][k])){P q,r;fmpq_poly_divrem(q.p,r.p,M[i][k].p,M[k][k].p);bounded(q);rowop(i,k,q);if(nonzero(r)){swaprow(k,i);restart=true;break;}}
   if(restart)continue;
   for(size_t j=k+1;j<n;j++)if(nonzero(M[k][j])){P q,r;fmpq_poly_divrem(q.p,r.p,M[k][j].p,M[k][k].p);bounded(q);colop(j,k,q);if(nonzero(r)){swapcol(k,j);restart=true;break;}}
   if(restart)continue;break;
  }
  Q lc;fmpq_poly_get_coeff_fmpq(lc.v,M[k][k].p,M[k][k].p->length-1);Q inv;fmpq_inv(inv.v,lc.v);P inverse,leading;fmpq_poly_set_coeff_fmpq(inverse.p,0,inv.v);fmpq_poly_set_coeff_fmpq(leading.p,0,lc.v);
  for(size_t j=0;j<n;j++)scale(M[k][j],inverse);for(size_t j=0;j<m;j++){scale(U[k][j],inverse);scale(Ui[j][k],leading);}gate();diagonal.push_back(M[k][k]);rank++;storage();
  if(rank%10==0)std::cout<<"POLYNOMIAL_RING_UNIMODULAR_PIVOTS "<<rank<<" operations "<<operations<<" seconds "<<seconds()<<std::endl;
 }
 for(size_t i=0;i<m;i++)for(size_t j=0;j<n;j++)if(!(i==j&&i<rank))need(!nonzero(M[i][j]),"complete diagonal source matrix");
 // Independent complete polynomial products against the original matrix.
 P sum,product;
 for(size_t i=0;i<m;i++)for(size_t j=0;j<m;j++){
  need(seconds()<120,"inverse identity budget");fmpq_poly_zero(sum.p);for(size_t h=0;h<m;h++)if(nonzero(Ui[i][h])&&nonzero(U[h][j])){fmpq_poly_mul(product.p,Ui[i][h].p,U[h][j].p);fmpq_poly_add(sum.p,sum.p,product.p);}need(i==j?fmpq_poly_is_one(sum.p):fmpq_poly_is_zero(sum.p),"actual polynomial left inverse identity");
 }
 for(size_t i=rank;i<m;i++)for(size_t j=0;j<n;j++){
  fmpq_poly_zero(sum.p);for(size_t h=0;h<m;h++)if(nonzero(U[i][h])&&nonzero(original[h][j])){fmpq_poly_mul(product.p,U[i][h].p,original[h][j].p);fmpq_poly_add(sum.p,sum.p,product.p);}need(!nonzero(sum),"all original source NF products");
 }
 for(size_t i=0;i<m;i++)for(size_t j=0;j<rank;j++){
  need(seconds()<120,"positive source combination budget");fmpq_poly_zero(sum.p);for(size_t h=0;h<n;h++)if(nonzero(original[i][h])&&nonzero(V[h][j])){fmpq_poly_mul(product.p,original[i][h].p,V[h][j].p);fmpq_poly_add(sum.p,sum.p,product.p);}fmpq_poly_mul(product.p,Ui[i][j].p,diagonal[j].p);need(fmpq_poly_equal(sum.p,product.p),"actual positive source basis identity");
 }
 size_t ri=rank;need(ri<m,"nonempty coefficient quotient");size_t col=0,row=0;bool hit=false;for(size_t i=0;i<m&&!hit;i++)for(size_t j=0;j<n;j++)if(nonzero(original[i][j])){row=i;col=j;hit=true;break;}need(hit,"actual negative control input");P changed=U[ri][row],one;fmpq_poly_one(one.p);fmpq_poly_add(changed.p,changed.p,one.p);fmpq_poly_zero(sum.p);for(size_t h=0;h<m;h++){const P&entry=h==row?changed:U[ri][h];if(nonzero(entry)&&nonzero(original[h][col])){fmpq_poly_mul(product.p,entry.p,original[h][col].p);fmpq_poly_add(sum.p,sum.p,product.p);}}need(nonzero(sum),"actual changed module NF coefficient rejected");
 need(seconds()<120,"complete module budget");std::ofstream out(argv[3]);out<<"{\"status\":\"EXACT_QQ_POLYNOMIAL_RING_MODULE_WITH_POSITIVE_FREE_PART\",\"ambient_rows\":"<<m<<",\"sources\":"<<n<<",\"rank\":"<<rank<<",\"diagonal\":[";for(size_t j=0;j<rank;j++){if(j)out<<",";emit_poly(out,diagonal[j]);}out<<"],\"ambient_transform_U\":";emit_matrix(out,U,m);out<<",\"ambient_inverse_Ui\":";emit_matrix(out,Ui,m);out<<",\"positive_source_columns_Vfirst\":";emit_matrix(out,V,rank);out<<",\"all_inverse_source_and_positive_products_exact\":true,\"actual_corrupt_NF_rejected\":true}\n";out.close();need(bool(out)&&seconds()<120,"module output budget");std::cout<<"PASS_UNIMODULAR_POLYNOMIAL_MODULE rank "<<rank<<" quotient "<<m-rank<<" seconds "<<seconds()<<std::endl;return 0;
}catch(const std::exception&e){std::cerr<<"BOUNDED_UNIMODULAR_MODULE_STOP: "<<e.what()<<std::endl;return 1;}}
