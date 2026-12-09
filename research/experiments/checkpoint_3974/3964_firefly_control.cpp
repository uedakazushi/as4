#include "firefly/Reconstructor.hpp"
#include <fstream>
using namespace firefly;
class Control:public BlackBoxBase<Control>{public:void prime_changed(){}template<typename F>std::vector<F>operator()(const std::vector<F>&v){auto x=v[0],y=v[1],t=v[2];return {(x*x+y*t+F(7))/(x*y+t+F(3)),(F(11)*x+t*t)/(y*y+F(2)),F(5)};}};
int main(){Control bb;Reconstructor<Control>r(3,1,1,bb);r.reconstruct();std::ofstream f("work/3964_firefly_control_results.txt");for(auto&a:r.get_result())f<<a.to_string({"x","y","t"})<<";\n";}
