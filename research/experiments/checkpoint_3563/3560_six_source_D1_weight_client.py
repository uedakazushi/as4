from pathlib import Path
s=Path('work/3545_global_weight_sketch_projection.cpp').read_text().replace('flint_set_num_threads(1)','flint_set_num_threads(2)')
Path('work/3560_six_source_D1_weight_client.cpp').write_text(s)
