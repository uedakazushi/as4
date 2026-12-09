#include <flint/fmpz_poly_mat.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <string>
#include <chrono>
#include <cmath>
#include <stdexcept>

void require(bool p,const char*s){if(!p)throw std::runtime_error(s);}
void exact(fmpz_poly_t q,const fmpz_poly_t a,const fmpz_poly_t b){fmpz_poly_t t;fmpz_poly_init(t);require(fmpz_poly_divides(t,a,b),"inexact polynomial division");fmpz_poly_swap(q,t);fmpz_poly_clear(t);}
void bound(const fmpz_poly_t p){require(fmpz_poly_degree(p)<=24000,"degree24000");require(fmpz_poly_max_bits(p)<=40000&&fmpz_poly_max_bits(p)>=-40000,"coefficient40000bit");}
void jsonpoly(std::ostream&o,const fmpz_poly_t p){o<<'[';fmpz_t c;fmpz_init(c);for(slong j=0;j<fmpz_poly_length(p);j++){fmpz_poly_get_coeff_fmpz(c,p,j);char*s=fmpz_get_str(nullptr,10,c);o<<(j?",":"")<<s;flint_free(s);}o<<']';fmpz_clear(c);}
int main(int argc,char**argv){try{
 require(argc==3,"two filenames");auto start=std::chrono::steady_clock::now();std::ifstream in(argv[1]);slong n,w;in>>n>>w;require(n>0&&n<=40&&w>=n&&w+n<=300,"40row300column gate");fmpz_poly_mat_t A,P,N,B,check;fmpz_poly_mat_init(A,n,w);fmpz_poly_mat_init(P,n,n);fmpz_poly_mat_init(N,n,n);fmpz_poly_mat_init(B,n,w);fmpz_poly_mat_init(check,n,n);fmpz_t c;fmpz_init(c);
 for(slong i=0;i<n;i++)for(slong j=0;j<w;j++){slong length;in>>length;require(length>=0&&length<=24001,"inputdegree24000");for(slong k=0;k<length;k++){std::string s;in>>s;require(bool(in)&&!fmpz_set_str(c,s.c_str(),10),"bad input");fmpz_poly_set_coeff_fmpz(fmpz_poly_mat_entry(A,i,j),k,c);}bound(fmpz_poly_mat_entry(A,i,j));if(j<n)fmpz_poly_set(fmpz_poly_mat_entry(P,i,j),fmpz_poly_mat_entry(A,i,j));}
 fmpz_poly_struct*content=new fmpz_poly_struct[n];for(slong j=0;j<n;j++){fmpz_poly_init(content+j);for(slong i=0;i<n;i++)fmpz_poly_gcd(content+j,content+j,fmpz_poly_mat_entry(P,i,j));require(!fmpz_poly_is_zero(content+j),"zero pivot column");for(slong i=0;i<n;i++)exact(fmpz_poly_mat_entry(P,i,j),fmpz_poly_mat_entry(P,i,j),content+j);}
 slong degree=0,bits=0;for(slong i=0;i<n;i++)for(slong j=0;j<n;j++){degree=std::max(degree,fmpz_poly_degree(fmpz_poly_mat_entry(P,i,j)));bits=std::max(bits,std::abs(fmpz_poly_max_bits(fmpz_poly_mat_entry(P,i,j))));}
 double minorbit=n*(double(bits)+std::log2(double(degree+1)))+std::lgamma(n+1)/std::log(2.0)+2;require(n*degree<=24000&&minorbit<=40000,"allminor prebound24000/40000");std::cout<<"PRIMITIVE_NATIVE_INVERSE_READY "<<n<<" degree "<<degree<<" bits "<<bits<<std::endl;
 fmpz_poly_t den,d,g;fmpz_poly_init(den);fmpz_poly_init(d);fmpz_poly_init(g);require(fmpz_poly_mat_inv(N,den,P),"singular pivot block");bound(den);for(slong i=0;i<n;i++)for(slong j=0;j<n;j++)bound(fmpz_poly_mat_entry(N,i,j));fmpz_poly_mat_mul(check,N,P);for(slong i=0;i<n;i++)for(slong j=0;j<n;j++)require(i==j?fmpz_poly_equal(fmpz_poly_mat_entry(check,i,j),den):fmpz_poly_is_zero(fmpz_poly_mat_entry(check,i,j)),"inverse product failed");fmpz_poly_mat_mul(B,N,A);
 std::ofstream out(argv[2]);out<<"{\"records\":[";
 for(slong i=0;i<n;i++){fmpz_poly_mul(d,den,content+i);bound(d);for(slong j=0;j<n;j++)require(i==j?fmpz_poly_equal(fmpz_poly_mat_entry(B,i,j),d):fmpz_poly_is_zero(fmpz_poly_mat_entry(B,i,j)),"original affine identity failed");fmpz_poly_set(g,d);for(slong j=0;j<n;j++)fmpz_poly_gcd(g,g,fmpz_poly_mat_entry(N,i,j));for(slong j=0;j<w;j++)fmpz_poly_gcd(g,g,fmpz_poly_mat_entry(B,i,j));exact(d,d,g);for(slong j=0;j<n;j++)exact(fmpz_poly_mat_entry(N,i,j),fmpz_poly_mat_entry(N,i,j),g);for(slong j=0;j<w;j++)exact(fmpz_poly_mat_entry(B,i,j),fmpz_poly_mat_entry(B,i,j),g);if(fmpz_sgn(fmpz_poly_lead(d))<0){fmpz_poly_neg(d,d);for(slong j=0;j<n;j++)fmpz_poly_neg(fmpz_poly_mat_entry(N,i,j),fmpz_poly_mat_entry(N,i,j));for(slong j=0;j<w;j++)fmpz_poly_neg(fmpz_poly_mat_entry(B,i,j),fmpz_poly_mat_entry(B,i,j));}out<<(i?",":"")<<"{\"row_denominator\":";jsonpoly(out,d);out<<",\"integer_row\":[";for(slong j=0;j<w;j++){bound(fmpz_poly_mat_entry(B,i,j));if(j)out<<',';jsonpoly(out,fmpz_poly_mat_entry(B,i,j));}out<<"],\"integer_change\":[";for(slong j=0;j<n;j++){bound(fmpz_poly_mat_entry(N,i,j));if(j)out<<',';jsonpoly(out,fmpz_poly_mat_entry(N,i,j));}out<<"]}";}
 out<<"],\"primitive_column_contents\":[";for(slong j=0;j<n;j++){if(j)out<<',';jsonpoly(out,content+j);}out<<"],\"primitive_pivot_max_degree\":"<<degree<<",\"primitive_pivot_max_bits\":"<<bits<<",\"all_minor_bit_bound\":"<<std::ceil(minorbit)<<",\"all_original_inverse_and_affine_products_exact\":true}\n";std::cout<<"NATIVE_PRIMITIVE_POSITIVE_INVERSE_PASS seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;return 0;
 }catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
