from pathlib import Path
s=Path('work/6613_parallel_H_unit_prefix.cpp').read_text()
s='// ORIGINAL kappa=3; serialized k is ORIGINAL tau. Exactly the six declared units.\n'+s
s=s.replace('#include <flint/fmpz_mpoly.h>','#include "6761_gzip_streams.hpp"\n#include <flint/fmpz_mpoly.h>')
s=s.replace('SN={"k","k-1","k+1","k+5","k-4","k-13","k^3+k^2+17*k+5"}','SN={"k","k-2","k-4","3*k-16","2*k-3","4*k+3"}')
s=s.replace('std::ifstream input(argv[1],std::ios::binary);','As4GzipInput input(argv[1]);')
s=s.replace('if(ex>>16)throw std::runtime_error("source not two parameter");','if(ex>>8)throw std::runtime_error("fixed kappa source must be univariate in ORIGINAL tau");')
s=s.replace('if(ex[0]>255||ex[1]>255||ex[2])','if(ex[0]>255||ex[1]||ex[2])')
s=s.replace('std::ofstream out(prefix+"_residual.bin",std::ios::binary);','std::ofstream pv(prefix+"_pivots.txt");pv<<0<<" "<<pivots.size()<<"\\n";for(auto [source,row]:pivots)pv<<source<<" "<<row<<"\\n";pv.close();\n As4GzipOutput out(prefix+"_residual.bin.gz.incomplete");')
s=s.replace('std::ofstream pv(prefix+"_pivots.txt");pv<<0<<" "<<pivots.size()<<"\\n";for(auto [source,row]:pivots)pv<<source<<" "<<row<<"\\n";std::ofstream report','if(std::rename((prefix+"_residual.bin.gz.incomplete").c_str(),(prefix+"_residual.bin.gz").c_str()))throw std::runtime_error("atomic gzip rename failure");std::ofstream report')
assert 'i=1;i<SF.size()' in s and s.count('std::ofstream pv')==1
Path('work/7045_fixed_kappa3_six_unit_prefix.cpp').write_text(s)
s=s.replace('#pragma omp parallel for num_threads(4) schedule(dynamic,1)','#pragma omp parallel for num_threads(1) schedule(dynamic,1)')
Path('work/7046_fixed_kappa3_six_unit_serial_prefix.cpp').write_text(s)
