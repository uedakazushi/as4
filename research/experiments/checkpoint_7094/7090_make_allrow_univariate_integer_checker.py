from pathlib import Path
s=Path('code/first_I_double_cubic_exact_integer_rows.cpp').read_text();s='// Full actual source can be dependent; no discovery minor or rank assertion required.\n'+s
s=s.replace('if(magic!=0x41533447||!n||!nt)','if(magic!=0x4153344C||!n||!nt)')
s=s.replace('std::set<uint64_t>minor;for(uint32_t j=0;j<n;j++)','std::set<uint64_t>minor;uint32_t nminor=r32(input);if(nminor>nrows)throw std::runtime_error("invalid optional minor count");for(uint32_t j=0;j<nminor;j++)')
s=s.replace('if(packed>>16)throw std::runtime_error("double source must depend only on k,tau");','if(packed>>8)throw std::runtime_error("actual source must be univariate in original tau");')
s=s.replace('Residual identities only; fresh original source, descent and828 prefix audit required','All displayed actual original univariate source rows only; original cyclic source/descent and closed denominator cover required separately')
Path('work/7090_original_univariate_allrow_integer_checker.cpp').write_text(s)
