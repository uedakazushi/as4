#include "6785_eleven_known_unit_arithmetic.hpp"
int main(){try{initialize_known_unit_context();if(SF.size()!=11)throw std::runtime_error("unit count");
 RatUnit a=from_polynomial(parse_polynomial("(k-2)^3*(2*k-1)^2*(k+5)"));if(a.e[9]!=3||a.e[10]!=2||!fmpz_mpoly_equal(a.n.p,parse_polynomial("k+5").p,CTX))throw std::runtime_error("new factor extraction");
 RatUnit k2=from_polynomial(parse_polynomial("k-2")),half=from_polynomial(parse_polynomial("2*k-1"));if(!known_unit(k2)||!known_unit(half))throw std::runtime_error("proved AS curve factors not units");
 RatUnit inverse=divide_by_known_unit(rational_constant("1"),multiply(k2,half));if(!same_canonical(multiply(inverse,multiply(k2,half)),rational_constant("1")))throw std::runtime_error("new inverses");
 RatUnit difference=add_or_subtract(k2,multiply(rational_constant("1/2"),half),true);if(!same_canonical(difference,rational_constant("-3/2")))throw std::runtime_error("new factor cleared identity");
 auto left=independent_expansion(inverse);if(!fmpz_mpoly_equal(left.denominator.p,parse_polynomial("(k-2)*(2*k-1)").p,CTX)||!fmpz_mpoly_is_one(left.numerator.p,CTX))throw std::runtime_error("independent new inverse expansion");
 for(auto text:{"k-2+1000000007","2*k-1+1000000007"}){RatUnit z=from_polynomial(parse_polynomial(text));if(known_unit(z)||z.e[9]||z.e[10])throw std::runtime_error("modular zero incorrectly treated as division");}
 bool rejected=false;try{divide_by_known_unit(rational_constant("1"),from_polynomial(parse_polynomial("k+5")));}catch(const std::runtime_error&){rejected=true;}if(!rejected)throw std::runtime_error("unknown k+5 inverse accepted");
 std::cout<<"PASS_ELEVEN_FACTORS_NEW_AS_UNIT_EXTRACTION_EXACT_INVERSES_CLEARED_IDENTITY_FALSE_MODULAR_ZEROS_UNKNOWN_INVERSE_REJECTED"<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
