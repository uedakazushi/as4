#include "7191_fifteen_unit_stream_IO.hpp"
int main(){try{initialize_known_unit_context();auto a=from_polynomial(parse_polynomial("(k-3)*(3*k-1)*(k+5+tau)"));if(a.e[13]!=1||a.e[14]!=1||!fmpz_mpoly_equal(a.n.p,parse_polynomial("k+5+tau").p,CTX))return 2;std::cout<<"PASS15INIT_FILTERS_AND_NEW_FACTORS\n";return 0;}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
