from pathlib import Path
s=Path('work/3568_crossweight_target_client.cpp').read_text();s=s.replace('#include <flint/nmod_mat.h>\n#include <flint/flint.h>','#include <givaro/modular.h>\n#include <fflas-ffpack/fflas-ffpack.h>\n#include <cmath>')
pos=s.index('using Col=')
helpers='''using slong=long;
struct As4Dense {size_t m,n;uint32_t p;std::vector<double>a;};
using as4_dense_mat_t=As4Dense[1];
inline void as4_dense_mat_init(as4_dense_mat_t A,size_t m,size_t n,uint32_t p){if(p>=67108864u)throw std::runtime_error("FFLAS double backend requires prime below2^26");A[0].m=m;A[0].n=n;A[0].p=p;A[0].a.assign(m*n,0.0);}
inline double& as4_dense_mat_entry(as4_dense_mat_t A,size_t i,size_t j){return A[0].a[i*A[0].n+j];}
inline slong as4_dense_mat_rref(as4_dense_mat_t A){auto&m=A[0];Givaro::Modular<double>F(m.p);std::vector<size_t>P(m.m),Q(m.n);auto r=FFPACK::ReducedRowEchelonForm(F,m.m,m.n,m.a.data(),m.n,P.data(),Q.data(),false,FFPACK::FfpackSlabRecursive);FFPACK::getReducedEchelonForm(F,FFLAS::FflasUpper,m.m,m.n,r,Q.data(),m.a.data(),m.n,FFPACK::FfpackSlabRecursive);for(auto&x:m.a){long long a=llround(x);if(x!=double(a))throw std::runtime_error("Nonintegral FFLAS field entry");if(a<0||a>=m.p){a%=m.p;if(a<0)a+=m.p;}x=double(a);}return r;}
inline void as4_dense_mat_clear(as4_dense_mat_t A){std::vector<double>().swap(A[0].a);}
'''
s=s[:pos]+helpers+s[pos:];s=s.replace('nmod_mat_','as4_dense_mat_').replace('nmod_mat_t','as4_dense_mat_t').replace('flint_set_num_threads(3);','');s=s.replace('DENSE_PROJECTION_READY','FFLAS_DENSE_PROJECTION_READY').replace('DENSE_PROJECTED_RANK','FFLAS_DENSE_PROJECTED_RANK').replace('multiplier_weight0_degree','multiplier_ALL_WEIGHTS_degree')
Path('work/3593_fflas_weight_sketch_client.cpp').write_text(s)
