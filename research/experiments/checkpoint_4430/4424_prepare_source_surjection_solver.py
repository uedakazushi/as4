from pathlib import Path
s=Path('work/4379_localized_D_euclidean.cpp').read_text()
s=s.replace('uint32_t ns=r32(f),nt=r32(f);','uint32_t ns=r32(f),input_nt=r32(f),nt=0;')
old='bool all=true;for(uint32_t j=ns;j<cols.size();j++)if(!cols[j]->empty())all=false;if(all){reason="ALL_TARGETS_ZERO_EXACT_QQ_D_LOCALIZED_MEMBERSHIP";break;}'
assert old in s;s=s.replace(old,'bool all=pivots.size()==rows.size();if(all){reason="ALL_SOURCE_ROWS_SPLIT_BY_EXACT_D_UNIT_PIVOTS";break;}')
s=s.replace('// Exact elimination over QQ(q) only: every nonzero polynomial is inverted.\n// Column contents and arbitrary pivots do not certify any fixed closed q.','// Exact source module surjectivity over QQ[q,1/D]. Only D-unit pivots are allowed.\n// All row pivots are required; zero target columns never trigger completion.')
Path('work/4424_source_surjection_solver.cpp').write_text(s)
