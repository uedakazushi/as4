from pathlib import Path
s=Path('work/6947_support14_exact_sparse_relation.cpp').read_text().replace('#include "6837_exact_R_determinant.hpp"','#include "6837_exact_R_determinant.hpp"\n#include "6955_fraction_free_source_kernel.hpp"',1)
a=s.index('std::vector<RatUnit>ell;for(size_t omitted=');b=s.index('Pol common;',a)
s=s[:a]+'''std::vector<std::vector<RatUnit>>frame;for(auto j:anchors){std::vector<RatUnit>equation;for(auto row:r)equation.push_back(value(j,row));frame.push_back(std::move(equation));}std::vector<RatUnit>ell=exact_rectangular_source_kernel_R(std::move(frame));std::cout<<"SHARED_FRACTION_FREE_SOURCE_KERNEL_FINISHED support "<<n<<" seconds "<<elapsed()<<std::endl;'''+s[b:]
s=s.replace('PASS_EXACT_SUPPORT14_ROW_RELATIONS_CERTIFICATE_OR_PROJECTION_ONLY_NOT_GLOBAL_NECESSITY','PASS_SHARED_FRACTION_FREE_SPARSE_ROW_RELATIONS_CERTIFICATE_OR_PROJECTION_ONLY_NOT_GLOBAL_NECESSITY')
Path('work/6956_shared_kernel_sparse_row_reduction.cpp').write_text(s)
s=Path('work/6948_support14_controls.py').read_text().replace('work/6947_support14_exact_sparse_relation','work/6956_shared_kernel_sparse_row_reduction').replace('6948_','6957_');Path('work/6957_shared_kernel_support14_controls.py').write_text(s)
