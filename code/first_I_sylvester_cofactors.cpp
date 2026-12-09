// Exact ZZ[k] cofactors avoid expansion of a long subresultant PRS.
#include <flint/fmpz_poly_mat.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
static void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
int main(int argc,char**argv){try{
 require(argc==2,"usage: cofactor INPUT_DIRECTORY");std::string dir=argv[1];auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
 size_t n,row,nnz;std::ifstream input(dir+"/input.txt");input>>n>>row>>nnz;require(bool(input)&&n>=2&&n<=32&&row<n&&nnz<=100000,"finite Sylvester input gates");
 std::remove((dir+"/cofactors.txt").c_str());std::remove((dir+"/cofactor_status.json").c_str());
 fmpz_poly_mat_t S,M;fmpz_poly_mat_init(S,n,n);fmpz_poly_mat_init(M,n-1,n-1);fmpz_t value;fmpz_init(value);
 for(size_t z=0;z<nnz;++z){size_t i,j,a;std::string c;input>>i>>j>>a>>c;require(bool(input)&&i<n&&j<n&&a<=40,"polynomial input degrees");require(fmpz_set_str(value,c.c_str(),10)==0&&fmpz_bits(value)<=512,"coefficient512bit gate");require(fmpz_poly_get_coeff_si(fmpz_poly_mat_entry(S,i,j),a)==0,"duplicate polynomial entry");fmpz_poly_set_coeff_fmpz(fmpz_poly_mat_entry(S,i,j),a,value);}
 fmpz_poly_t cof[2];for(size_t basis=0;basis<2;++basis){require(seconds()<600,"cofactor600second gate");fmpz_poly_init(cof[basis]);size_t ii=0;
  for(size_t i=0;i<n;++i)if(i!=row){size_t jj=0;for(size_t j=0;j<n;++j)if(j!=basis){fmpz_poly_set(fmpz_poly_mat_entry(M,ii,jj),fmpz_poly_mat_entry(S,i,j));++jj;}++ii;}
  fmpz_poly_mat_det(cof[basis],M);if((row+basis)%2)fmpz_poly_neg(cof[basis],cof[basis]);require(fmpz_poly_degree(cof[basis])<=1240,"cofactor output-degree gate");
  for(slong a=0;a<fmpz_poly_length(cof[basis]);++a){fmpz_poly_get_coeff_fmpz(value,cof[basis],a);require(fmpz_bits(value)<=20000,"cofactor output20000bit gate");}
  std::cout<<"EXACT_SYLVESTER_COFACTOR "<<basis<<" degree "<<fmpz_poly_degree(cof[basis])<<" seconds "<<seconds()<<std::endl;
 }
 require(seconds()<600,"cofactor600second completion gate");std::ofstream out(dir+"/cofactors.txt");
 for(size_t basis=0;basis<2;++basis){out<<fmpz_poly_length(cof[basis]);for(slong a=0;a<fmpz_poly_length(cof[basis]);++a){fmpz_poly_get_coeff_fmpz(value,cof[basis],a);char*s=fmpz_get_str(nullptr,10,value);out<<' '<<s;flint_free(s);}out<<'\n';}
 std::ofstream status(dir+"/cofactor_status.json");status<<"{\"status\":\"EXACT_INTEGER_SYLVESTER_TWO_COFACTORS\",\"matrix_size\":"<<n<<",\"adjugate_column\":"<<row<<",\"seconds\":"<<seconds()<<"}\n";
 for(auto&c:cof)fmpz_poly_clear(c);fmpz_clear(value);fmpz_poly_mat_clear(S);fmpz_poly_mat_clear(M);return 0;
 }catch(const std::exception&e){std::cerr<<"NO_COFACTOR_PROOF: "<<e.what()<<std::endl;return 1;}}
