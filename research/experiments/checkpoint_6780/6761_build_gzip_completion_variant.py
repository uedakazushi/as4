from pathlib import Path
p=Path('work/6756_unitizer_completion_known_unit_prefix.cpp').read_text()
p=p.replace('#include <omp.h>','#include <omp.h>\n#include "6761_gzip_streams.hpp"')
p=p.replace('std::ifstream input(argv[1],std::ios::binary);','As4GzipInput input(argv[1]);')
p=p.replace('std::ofstream compact(prefix+"_factorized.bin",std::ios::binary);','As4GzipOutput compact(prefix+"_factorized.bin.gz");')
Path('work/6761_gzip_unitizer_completion_prefix.cpp').write_text(p)
