#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <iostream>
#include <vector>
#include <stdexcept>
#include "first_I_shared_denominator.hpp"
static void check(bool b,const char*s){if(!b)throw std::runtime_error(s);}
int main(){try{
 constexpr size_t n=257;fmpz*nums=_fmpz_vec_init(n);fmpz*residues=_fmpz_vec_init(n);std::vector<fmpq>q(n);for(auto&v:q)fmpq_init(&v);
 fmpz_t D,M,inverse,tmp;fmpz_init(D);fmpz_init(M);fmpz_init(inverse);fmpz_init(tmp);fmpz_one(D);fmpz_mul_2exp(D,D,159);fmpz_add_ui(D,D,1234567891);fmpz_one(M);fmpz_mul_2exp(M,M,250);check(fmpz_invmod(inverse,D,M),"nonunit synthetic denominator");
 flint_rand_t rng;flint_randinit(rng);flint_randseed(rng,194827,989377);
 for(size_t i=0;i<n;++i){fmpz_randbits(nums+i,rng,150);if(i%2)fmpz_neg(nums+i,nums+i);fmpz_mul(tmp,nums+i,inverse);fmpz_mod(residues+i,tmp,M);}
 fmpq_t individual,expected;fmpq_init(individual);fmpq_init(expected);fmpq_set_fmpz_frac(expected,nums,D);
 bool scalar_ok=fmpq_reconstruct_fmpz(individual,residues,M)&&fmpq_equal(individual,expected);check(!scalar_ok,"synthetic case did not separate simultaneous from individual reconstruction");
 for(size_t samples:{4U,8U,16U}){
  check(as4_shared_denominator(q.data(),residues,n,M,samples),"shared denominator not recovered");
  for(size_t i=0;i<n;++i){fmpq_set_fmpz_frac(expected,nums+i,D);check(fmpq_equal(&q[i],expected),"full exact shared-fraction mismatch");}
 }
 // Change a residue outside both selected LLL coordinate sets. Either
 // candidate rejection OR the actual full equations must reject it.
 fmpz_one(tmp);fmpz_mul_2exp(tmp,tmp,249);fmpz_add_ui(tmp,tmp,12345);fmpz_add(residues+4,residues+4,tmp);fmpz_mod(residues+4,residues+4,M);
 bool candidate=as4_shared_denominator(q.data(),residues,n,M,4);bool full_identity=candidate;
 if(candidate)for(size_t i=0;i<n;++i){fmpq_set_fmpz_frac(expected,nums+i,D);if(!fmpq_equal(&q[i],expected))full_identity=false;}
 check(!full_identity,"changed held-out residue falsely accepted as original exact equations");
 std::cout<<"PASS_SHARED_DENOMINATOR_257_EXACT_FRACTIONS_AND_CHANGED_HELDOUT_RESIDUE\n";
 fmpq_clear(individual);fmpq_clear(expected);for(auto&v:q)fmpq_clear(&v);_fmpz_vec_clear(nums,n);_fmpz_vec_clear(residues,n);fmpz_clear(D);fmpz_clear(M);fmpz_clear(inverse);fmpz_clear(tmp);flint_randclear(rng);return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
