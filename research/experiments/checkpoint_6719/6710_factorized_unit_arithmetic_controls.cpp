#include "6709_factorized_known_unit_arithmetic.hpp"
int main(){try{
 initialize_known_unit_context();Pol A=parse_polynomial("k^2+tau+7"),B=parse_polynomial("k*tau-3"),D=parse_polynomial("12*k^3*tau^2*(tau-2)^2*((k+5)*tau-6*k+6)"),E=parse_polynomial("-15*k*tau^3*(tau-4)*(k^2-k*tau+2*k+1)*((5*k+1)*tau+6*k-6)");
 RatUnit a=divide_by_known_unit(from_polynomial(A),from_polynomial(D)),b=divide_by_known_unit(from_polynomial(B),from_polynomial(E));
 Pol left=mul(A,E),right=mul(B,D),sum;fmpz_mpoly_add(sum.p,left.p,right.p,CTX);Pol denominator=mul(D,E);RatUnit c=add_or_subtract(a,b,false);if(!independent_cleared_identity(c,sum,denominator))throw std::runtime_error("addition cleared identity");
 Pol diff;fmpz_mpoly_sub(diff.p,left.p,right.p,CTX);if(!independent_cleared_identity(add_or_subtract(a,b,true),diff,denominator))throw std::runtime_error("subtraction cleared identity");
 if(!independent_cleared_identity(multiply(a,b),mul(A,B),denominator))throw std::runtime_error("multiplication cleared identity");
 RatUnit q=rational_constant("-315/128");RatUnit lhs=multiply(q,add_or_subtract(a,b,false)),rhs=add_or_subtract(multiply(q,a),multiply(q,b),false);if(!same_canonical(lhs,rhs))throw std::runtime_error("canonical distributivity");
 RatUnit zero=add_or_subtract(a,a,true);if(nonzero(zero))throw std::runtime_error("zero cancellation");
 RatUnit p=from_polynomial(parse_polynomial("17*tau+16")),s=from_polynomial(parse_polynomial("-tau-16"));RatUnit value=negate(add_or_subtract(p,multiply(rational_constant("17"),s),false));if(!same_canonical(value,rational_constant("256")))throw std::runtime_error("comaximal row combination");
 RatUnit unknown=from_polynomial(parse_polynomial("k+5"));if(known_unit(unknown))throw std::runtime_error("unknown kplusfive treated asunit");bool rejected=false;try{divide_by_known_unit(a,unknown);}catch(const std::runtime_error&e){rejected=std::string(e.what())=="attempt to invert unknown coefficient factor";}if(!rejected)throw std::runtime_error("unknown inverse not rejected");
 RatUnit negative=c;negative.e[3]++;if(independent_cleared_identity(negative,sum,denominator))throw std::runtime_error("wrong actual tau4 unit exponent accepted");
 std::cout<<"PASS_FACTORIZED_KNOWN_UNIT_ARITHMETIC_EXACT_CLEARED_IDENTITIES_CANONICAL_DISTRIBUTIVITY_UNKNOWN_INVERSE_REJECTION_AND_WRONG_EXPONENT_NEGATIVE"<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
