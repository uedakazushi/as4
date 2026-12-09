from pathlib import Path
s=Path('work/3906_global_QQ_fractionfree_replay.cpp').read_text();g=Path('work/3907_parallel_multivariate_fractionfree.cpp').read_text().replace('nmod_mpoly','fmpz_mpoly');s='#include <omp.h>\n'+s
a=s.index('void primitive(');b=s.index('\nint main',a);aa=g.index('void primitive(');bb=g.index('\nint main',aa);s=s[:a]+g[aa:bb]+s[b:]
a=s.index('for(auto j:affected){if(j==pc)continue;');b=s.index('for(auto&[r,a]:pivot)rows[r].erase(pc);',a);aa=g.index('struct Delta{');bb=g.index('for(auto&[r,a]:pivot)rows[r].erase(pc);',aa);s=s[:a]+g[aa:bb]+s[b:];Path('work/3908_parallel_QQ_fractionfree_replay.cpp').write_text(s);print('PREPARED_CHEAP_GCD_PARALLEL_QQ_REPLAY')
