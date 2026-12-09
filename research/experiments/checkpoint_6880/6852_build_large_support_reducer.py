from pathlib import Path
s=Path('work/6837_exact_general_sparse_row_reduction.cpp').read_text().replace('size>6','size>13').replace('support2..6','support2..13')
s=s.replace('ell.push_back(omitted%2?negate(d):d);','ell.push_back(omitted%2?negate(d):d);if(n>=10)std::cout<<"EXACT_COFACTOR_FINISHED "<<omitted+1<<" / "<<n<<" seconds "<<elapsed()<<std::endl;',1)
s=s.replace('Relation result=attempt(rows,anchors);','std::cout<<"BEGIN_EXACT_SPARSE_CANDIDATE "<<id<<" support "<<size<<" seconds "<<elapsed()<<std::endl;Relation result=attempt(rows,anchors);',1)
Path('work/6852_exact_large_sparse_row_reduction.cpp').write_text(s)
s=Path('work/6838_general_sparse_row_controls.py').read_text().replace('for m in [4,6]:','for m in [12,13]:').replace('work/6837_exact_general_sparse_row_reduction','work/6852_exact_large_sparse_row_reduction').replace('6838_','6852_').replace('SUPPORT_FOUR_AND_SIX','SUPPORT_TWELVE_AND_THIRTEEN')
Path('work/6852_large_sparse_row_controls.py').write_text(s)
