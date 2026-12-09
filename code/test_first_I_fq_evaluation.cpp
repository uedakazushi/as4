// Full comparison in an irreducible degree28 field, including parallel rows.
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <algorithm>
#include <future>
#include <iostream>
#include <stdexcept>
#include <vector>
using U=uint64_t;
static void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
struct Entry{size_t r,c,a,t;U residue;};
#define Component ScalarComponent
#include "first_I_fq_component.hpp"
#undef Component
#include "first_I_fq_evaluation_component.hpp"
int main(){
 const U p=8387609;const size_t n=140,e=28,md=28;
 std::vector<U>h={3057241,4402714,7089980,4916237,5646746,5526565,5357551,7806147,1258905,912988,1534424,4310799,8067077,1129099,6561607,5269427,4350354,5129296,3287377,5125453,2421385,1924032,5838815,3530434,6177778,7723936,4972279,4532096,1};
 nmod_poly_t H;nmod_poly_init(H,p);for(size_t a=0;a<h.size();++a)nmod_poly_set_coeff_ui(H,a,h[a]);require(nmod_poly_is_irreducible(H),"fixture must be irreducible");nmod_poly_clear(H);
 std::vector<U>ell0={1},ell1={2,1};ScalarComponent reference(e,n,p,h,md,5000,ell0,ell1);Component evaluated(e,n,p,h,md,5000,ell0,ell1);
 std::vector<Entry>entries;std::vector<int>positions(n);std::vector<size_t>selected(n);U state=4175621;auto rng=[&](){state=(state*48271)%2147483647;return state%p;};
 for(size_t i=0;i<n;++i){positions[i]=i;selected[i]=i;for(size_t j=0;j<n;++j)for(size_t z=0;z<3;++z)entries.push_back({i,j,(i+3*j+7*z)%e,z%2,rng()});}
 reference.build(entries,positions);evaluated.build(entries,positions);
 for(size_t trial=0;trial<4;++trial){std::vector<U>rhs(2*n*(md+1));for(auto&v:rhs)v=rng();auto a=reference.solve(rhs,md+1,selected,n);auto b=evaluated.solve(rhs,md+1,selected,n);require(a==b,"evaluation action differs from full coefficient convolution");
  if(!trial){evaluated.interpolation[0]=(evaluated.interpolation[0]+1)%p;auto bad=evaluated.solve(rhs,md+1,selected,n);require(bad!=a,"actual interpolation corruption was not detected");evaluated.interpolation[0]=(evaluated.interpolation[0]+p-1)%p;}}
 require(evaluated.evaluated_inverse.size()*sizeof(uint32_t)<n*n*e*sizeof(U),"storage bound");
 std::cout<<"PASS_EXACT_FQ28_ALL15680_COMPONENTS_PARALLEL_AND_INTERPOLATION_CORRUPTION"<<std::endl;
}
