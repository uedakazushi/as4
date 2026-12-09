from pathlib import Path
p=Path('work/6798_thirteen_unit_expanded_dependencies.cpp').read_text();old='"k-8","8*k-1"};';assert p.count(old)==1;p=p.replace(old,'"k-8","8*k-1","k-3","3*k-1"};');Path('work/7190_fifteen_unit_expanded_dependencies.cpp').write_text(p)
s=Path('work/6798_thirteen_known_unit_arithmetic.hpp').read_text().replace('6798_thirteen_unit_expanded_dependencies.cpp','7190_fifteen_unit_expanded_dependencies.cpp');s=s.replace('std::array<int64_t,13>','std::array<int64_t,15>');s=s.replace(',11>',',13>').replace('<11;','<13;').replace('SF.size()!=13','SF.size()!=15').replace('expected thirteen factors','expected fifteen factors')
s=s.replace('filter_pow(8,FILTER_PRIME-2)};filter_tau=', 'filter_pow(8,FILTER_PRIME-2),3,filter_pow(3,FILTER_PRIME-2)};filter_tau=');s=s.replace('7,7,7,7};','7,7,7,7,7,7};');assert 'filter_k={7,7,7,1,FILTER_PRIME-1,7,7,2,filter_pow(2,FILTER_PRIME-2),8,filter_pow(8,FILTER_PRIME-2),3,filter_pow(3,FILTER_PRIME-2)}'in s
Path('work/7190_fifteen_known_unit_arithmetic.hpp').write_text(s)
print('WROTE_NEW_15_FACTOR_ARITHMETIC_COPIES_OLD_PINNED_FILES_UNCHANGED')
