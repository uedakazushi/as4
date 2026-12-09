// Candidate discovery only. No LLL or sampled-height success certifies
// membership: the caller must verify every ORIGINAL polynomial row.
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
static bool as4_shared_denominator(fmpq*rat,const fmpz*residues,size_t count,const fmpz_t modulus,size_t sample_size,fmpz*denominator_hint=nullptr){
 if(count<sample_size||sample_size<2||sample_size>16||fmpz_bits(modulus)<64)return false;
 fmpz_mat_t lattice,transform;fmpz_mat_init(lattice,sample_size+1,sample_size+1);fmpz_mat_init(transform,sample_size+1,sample_size+1);fmpz_mat_one(transform);
 fmpz_one(fmpz_mat_entry(lattice,0,0));
 for(size_t z=0;z<sample_size;++z){size_t j=z*(count-1)/(sample_size-1);fmpz_set(fmpz_mat_entry(lattice,0,z+1),residues+j);fmpz_set(fmpz_mat_entry(lattice,z+1,z+1),modulus);}
 fmpz_lll_t context;fmpz_lll_context_init_default(context);fmpz_lll_wrapper(lattice,transform,context);
 fmpz_t D,primary,first,content,value,twice;fmpz_init(D);fmpz_init(primary);fmpz_init(first);fmpz_init(content);fmpz_init(value);fmpz_init(twice);bool passed=false;slong margin=16;slong bits=fmpz_bits(modulus);
 auto numerator=[&](size_t j){fmpz_mul(value,D,residues+j);fmpz_mod(value,value,modulus);fmpz_mul_2exp(twice,value,1);if(fmpz_cmp(twice,modulus)>0)fmpz_sub(value,value,modulus);};
 for(size_t row=0;row<=sample_size&&!passed;++row){
  if(fmpz_is_zero(fmpz_mat_entry(lattice,row,0)))continue;
  fmpz_zero(content);for(size_t j=0;j<=sample_size;++j)fmpz_gcd(content,content,fmpz_mat_entry(lattice,row,j));
  fmpz_divexact(primary,fmpz_mat_entry(lattice,row,0),content);fmpz_abs(primary,primary);
  if(fmpz_bits(primary)>200000||fmpz_bits(primary)>bits-margin)continue;
  if(fmpz_is_zero(first))fmpz_set(first,primary);
  for(size_t attempt=0;attempt<2&&!passed;++attempt){
   if(!attempt)fmpz_set(D,primary);
   else{if(!denominator_hint||fmpz_is_zero(denominator_hint))continue;fmpz_lcm(D,primary,denominator_hint);}
   if(fmpz_bits(D)>200000||fmpz_bits(D)>bits-margin)continue;
   bool plausible=true;
  // Extra coordinates only reject expensive guesses. This is never the
  // proof criterion; every coordinate is reconstructed below as well.
  for(size_t z=0;z<64&&plausible;++z){size_t j=z*(count-1)/63;numerator(j);if(fmpz_bits(value)>bits-margin)plausible=false;}
  if(!plausible)continue;
  for(size_t j=0;j<count&&plausible;++j){numerator(j);if(fmpz_bits(value)>bits-margin){plausible=false;break;}fmpq_set_fmpz_frac(rat+j,value,D);}
   if(plausible){passed=true;std::cout<<"SHARED_DENOMINATOR_CANDIDATE samples "<<sample_size<<" denominator_bits "<<fmpz_bits(D)<<" modulus_bits "<<bits<<std::endl;}
  }
 }
 if(!passed&&denominator_hint&&!fmpz_is_zero(first)){if(fmpz_is_zero(denominator_hint))fmpz_set(denominator_hint,first);else{fmpz_lcm(D,denominator_hint,first);if(fmpz_bits(D)<=bits-margin)fmpz_set(denominator_hint,D);}}
 fmpz_clear(D);fmpz_clear(primary);fmpz_clear(first);fmpz_clear(content);fmpz_clear(value);fmpz_clear(twice);fmpz_mat_clear(lattice);fmpz_mat_clear(transform);return passed;
}
