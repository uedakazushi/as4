#include <flint/fmpq.h>
#include <flint/fmpz_vec.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>
#include "first_I_grouped_reconstruction.hpp"
static void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
int main(){const size_t groups=16,degree=17,count=groups*degree;
 fmpz_t modulus,D,N,inverse,common;fmpz_init_set_ui(modulus,7);fmpz_init(D);fmpz_init(N);fmpz_init(inverse);fmpz_init_set_ui(common,1);fmpz_pow_ui(modulus,modulus,96);
 fmpz*res=_fmpz_vec_init(count);std::vector<fmpq>known(count),got(count);for(auto&q:known)fmpq_init(&q);for(auto&q:got)fmpq_init(&q);
 for(size_t g=0;g<groups;++g){fmpz_one(D);fmpz_mul_2exp(D,D,100);fmpz_add_ui(D,D,123457+7919*g);while(fmpz_fdiv_ui(D,7)==0)fmpz_add_ui(D,D,1);fmpz_lcm(common,common,D);require(fmpz_invmod(inverse,D,modulus),"denominator unit");
  for(size_t j=0;j<degree;++j){size_t at=g*degree+j;fmpz_one(N);fmpz_mul_2exp(N,N,90);fmpz_add_ui(N,N,194827+1009*j+17*g);if((g+j)%2)fmpz_neg(N,N);fmpq_set_fmpz_frac(&known[at],N,D);fmpz_mul(res+at,N,inverse);fmpz_mod(res+at,res+at,modulus);}}
 require(fmpz_bits(common)>fmpz_bits(modulus),"test needs globally excessive denominator");
 require(as4_grouped_rational_reconstruct(got.data(),res,groups,degree,modulus),"grouped reconstruction failed");for(size_t j=0;j<count;++j)require(fmpq_equal(&known[j],&got[j]),"full rational value mismatch");
 // A changed residue can itself describe a short fraction (here y+1).
 // Discovery must not be mistaken for proof: compare ALL original values.
 fmpz_add_ui(res+1,res+1,1);bool candidate=as4_grouped_rational_reconstruct(got.data(),res,groups,degree,modulus);bool original_equations=candidate;
 if(candidate)for(size_t j=0;j<count;++j)if(!fmpq_equal(&known[j],&got[j]))original_equations=false;require(!original_equations,"heldout corruption passed original equations");
 std::cout<<"PASS_GROUPED_ALL272_EXACT_FRACTIONS_WITH_GLOBALLY_EXCESSIVE_DENOMINATOR_AND_HELDOUT_CORRUPTION"<<std::endl;
 for(auto&q:known)fmpq_clear(&q);for(auto&q:got)fmpq_clear(&q);_fmpz_vec_clear(res,count);fmpz_clear(modulus);fmpz_clear(D);fmpz_clear(N);fmpz_clear(inverse);fmpz_clear(common);
}
