// Candidate discovery per weight polynomial, followed by ALL original rows.
// A common denominator across unrelated weight polynomials is not required.
static bool as4_grouped_rational_reconstruct(fmpq*rat,const fmpz*residues,size_t groups,size_t degree,const fmpz_t modulus){
 fmpq_t q;fmpq_init(q);fmpz_t D,value,twice;fmpz_init(D);fmpz_init(value);fmpz_init(twice);bool all=true;slong bits=fmpz_bits(modulus);
 for(size_t group=0;group<groups&&all;++group){bool found=false;
  for(size_t samples:{size_t(4),size_t(8),size_t(16)}){samples=std::min(samples,degree);fmpz_one(D);bool good=true;
   for(size_t z=0;z<samples;++z){size_t j=group*degree+(samples==1?0:z*(degree-1)/(samples-1));if(!fmpq_reconstruct_fmpz(q,residues+j,modulus)){good=false;break;}fmpz_lcm(D,D,fmpq_denref(q));}
   if(!good||fmpz_bits(D)>200000)continue;
   for(size_t a=0;a<degree;++a){size_t j=group*degree+a;fmpz_mul(value,D,residues+j);fmpz_mod(value,value,modulus);fmpz_mul_2exp(twice,value,1);if(fmpz_cmp(twice,modulus)>0)fmpz_sub(value,value,modulus);
    // A wrong or incomplete sample denominator almost always fails here.
    // Passing is ONLY a candidate; no identity is inferred from height.
    if(fmpz_bits(value)>bits-16){good=false;break;}fmpq_set_fmpz_frac(rat+j,value,D);
   }
   if(good){found=true;break;}if(samples==degree)break;
  }
  if(!found)all=false;
 }
 fmpq_clear(q);fmpz_clear(D);fmpz_clear(value);fmpz_clear(twice);return all;
}
