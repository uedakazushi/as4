from pathlib import Path
s=Path('work/6837_exact_R_determinant.hpp').read_text().replace('6798_thirteen_known_unit_arithmetic.hpp','7190_fifteen_known_unit_arithmetic.hpp');Path('work/7205_exact_R15_determinant.hpp').write_text(s)
s=Path('work/6955_fraction_free_source_kernel.hpp').read_text().replace('6837_exact_R_determinant.hpp','7205_exact_R15_determinant.hpp');Path('work/7205_fraction_free_R15_source_kernel.hpp').write_text(s)
