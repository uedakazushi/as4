#include <boost/multiprecision/cpp_int.hpp>
#include <cstdint>
#include <iostream>
#include <stdexcept>
using U=uint64_t;using I=boost::multiprecision::int256_t;
static void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
#include "first_I_residual192.hpp"
static I value(const Residual192&r){I v=0;for(size_t j=3;j;--j){v<<=64;v+=r.limbs[j-1];}if(r.limbs[2]>>63)v-=I(1)<<192;return v;}
static U state=194827;
static U next(){state=state*6364136223846793005ULL+1442695040888963407ULL;return state;}
int main(){try{
 U p=8387609;I power=I(1)<<192;U p192=U(power%p);
 for(size_t trial=0;trial<4000;++trial){
  I start=(I(next()&((U(1)<<52)-1))<<128)+(I(next())<<64)+next();if(next()&1)start=-start;
  I coeff=(I(next()&((U(1)<<36)-1))<<128)+(I(next())<<64)+next();if(next()&1)coeff=-coeff;U digit=next()%p;
  Residual192 r(start);r.submul(Coefficient192(coeff),digit);I expected=start-coeff*digit;
  require(value(r)==expected,"full192 subtract-multiply mismatch");I rem=expected%p;if(rem<0)rem+=p;require(r.modulo(p,p192)==U(rem),"negative192 modulo mismatch");
  I small=next();if(next()&1)small=-small;Residual192 rs(start);rs.submul64(Coefficient192(small),digit);require(value(rs)==start-small*digit,"one-limb192 subtract-multiply mismatch");
  __int128_t packed=(__int128_t(next()&((U(1)<<58)-1))<<64)+next();if(next()&1)packed=-packed;Residual192 rt(start);rt.sub_signed128(packed);require(value(rt)==start-I(packed),"fused signed128 row subtraction mismatch");
  I q=(I(next()&((U(1)<<35)-1))<<128)+(I(next())<<64)+next();if(next()&1)q=-q;Residual192 divisible(q*p);divisible/=p;require(value(divisible)==q,"exact signed192 division mismatch");
 }
 for(unsigned bit:{0U,63U,64U,65U,127U,128U,129U,180U,187U})for(int sign:{-1,1})for(int delta:{-1,0,1}){
  I n=sign*((I(1)<<bit)+delta);Residual192 r(n);require(value(r)==n,"boundary192 initialization mismatch");r.submul(Coefficient192(I(-1)),p);require(value(r)==n+p,"boundary192 carry mismatch");
 }
 std::cout<<"PASS_RESIDUAL192_4000_FULL_INTEGER_COMPARISONS_AND_BOUNDARIES\n";return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
