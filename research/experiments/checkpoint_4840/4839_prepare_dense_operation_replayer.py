from pathlib import Path
s=Path('work/4828_exact_rank_operation_replayer.cpp').read_text();newsrc=Path('work/4836_dense_source_rank_engine.cpp').read_text();a=newsrc.index('Pol mul(');b=newsrc.index('\nPol gcdp(',a);dense=newsrc[a:b];a=s.index('Pol mul(');b=s.index('\nPol gcdp(',a);s=s[:a]+dense+s[b:];Path('work/4839_dense_exact_rank_operation_replayer.cpp').write_text(s)
