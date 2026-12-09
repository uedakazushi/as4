// Exact two's-complement192-bit residuals. Production requires |r|<2^188;
// coefficient magnitudes<2^166 and digit<2^24. No signed C++ overflow.
struct Coefficient192{
 U limbs[3]={0,0,0};bool negative=false;
 explicit Coefficient192(const I&v){
  auto b=v.backend();negative=b.sign();require(b.size()<=3,"coefficient192 limb gate");
  for(size_t j=0;j<b.size();++j)limbs[j]=b.limbs()[j];
  require(limbs[2]<(U(1)<<38),"coefficient166bit gate");
 }
};
struct Residual192{
 U limbs[3]={0,0,0};
 Residual192()=default;
 Residual192(const I&v){
  auto b=v.backend();require(b.size()<=3,"residual192 initialization gate");
  for(size_t j=0;j<b.size();++j)limbs[j]=b.limbs()[j];
  require(!(limbs[2]>>63),"residual191bit magnitude gate");
  if(b.sign())negate();
 }
 void negate(){U carry=1;for(size_t j=0;j<3;++j){__uint128_t t=__uint128_t(~limbs[j])+carry;limbs[j]=U(t);carry=U(t>>64);}}
 void submul(const Coefficient192&c,U digit){
  U product[3];__uint128_t carry=0;
  for(size_t j=0;j<3;++j){__uint128_t t=__uint128_t(c.limbs[j])*digit+carry;product[j]=U(t);carry=t>>64;}
  // |c|<2^166,digit<2^24 makes the fourth product limb zero.
  U mask=c.negative?0:~U(0),addcarry=c.negative?0:1;
  for(size_t j=0;j<3;++j){__uint128_t t=__uint128_t(limbs[j])+(product[j]^mask)+addcarry;limbs[j]=U(t);addcarry=U(t>>64);}
 }
 // Caller checks the coefficient fits one limb once per source column
 // entry, outside the loop over all digit coordinates.
 void submul64(const Coefficient192&c,U digit){
  __uint128_t product=__uint128_t(c.limbs[0])*digit;U mask=c.negative?0:~U(0),carry=c.negative?0:1;
  __uint128_t t=__uint128_t(limbs[0])+(U(product)^mask)+carry;limbs[0]=U(t);carry=U(t>>64);
  t=__uint128_t(limbs[1])+(U(product>>64)^mask)+carry;limbs[1]=U(t);carry=U(t>>64);
  t=__uint128_t(limbs[2])+mask+carry;limbs[2]=U(t);
 }
 // The caller proves |v|<2^124 before using this fused row update.
 void sub_signed128(__int128_t v){
  __uint128_t bits=static_cast<__uint128_t>(v);U words[3]={U(bits),U(bits>>64),v<0?~U(0):U(0)},carry=1;
  for(size_t j=0;j<3;++j){__uint128_t t=__uint128_t(limbs[j])+~words[j]+carry;limbs[j]=U(t);carry=U(t>>64);}
 }
 U modulo(U p,U two192)const{
  U r=0;for(size_t j=3;j;--j)r=U(((__uint128_t(r)<<64)+limbs[j-1])%p);
  if(limbs[2]>>63)r=(r+p-two192)%p;return r;
 }
 Residual192&operator/=(U p){
  bool negative=limbs[2]>>63;if(negative)negate();U r=0;
  for(size_t j=3;j;--j){__uint128_t t=(__uint128_t(r)<<64)+limbs[j-1];limbs[j-1]=U(t/p);r=U(t%p);}
  require(!r,"nonintegral residual192 division");if(negative)negate();return *this;
 }
};
