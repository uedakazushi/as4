from pathlib import Path
import re
old=Path('work/7190_fifteen_unit_expanded_dependencies.cpp').read_text();start=old.index('static fmpz_mpoly_ctx_t CTX;');end=old.index('bool split_sunit',start);prologue='''#pragma once
#include <flint/fmpz_mpoly.h>
#include <flint/fmpq.h>
#include <algorithm>
#include <array>
#include <map>
#include <vector>
#include <string>
#include <limits>
#include <iostream>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <set>
#include <chrono>
#include <cstdint>
'''+old[start:end]
prologue=prologue.replace('using Col=std::unordered_map<uint32_t,Pol>;\n','')
prologue=prologue.replace('"3*k-1"};','"3*k-1","k-5","5*k-1","k+2","2*k+1","k+5","5*k+1"};')
a=old.index('bool nz(');b=old.index('void primitive(',a);prologue+=old[a:b]
prologue+='''\nuint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short u32");return x;}uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short u64");return x;}\n'''
s=Path('work/7190_fifteen_known_unit_arithmetic.hpp').read_text();s=s[s.index('using Powers='):];s=s.replace('std::array<int64_t,15>','std::array<int64_t,21>').replace(',13>',',19>').replace('i<13','i<19').replace('j<13','j<19').replace('SF.size()!=15','SF.size()!=21').replace('expected fifteen factors','expected twentyone factors')
s=re.sub(r'filter_k=\{[^}]+\};','filter_k={7,7,7,1,FILTER_PRIME-1,7,7,2,filter_pow(2,FILTER_PRIME-2),8,filter_pow(8,FILTER_PRIME-2),3,filter_pow(3,FILTER_PRIME-2),5,filter_pow(5,FILTER_PRIME-2),FILTER_PRIME-2,FILTER_PRIME-filter_pow(2,FILTER_PRIME-2),FILTER_PRIME-5,FILTER_PRIME-filter_pow(5,FILTER_PRIME-2)};',s)
s=re.sub(r'filter_tau=\{[^}]+\};','filter_tau={2,4,64*filter_pow(7,FILTER_PRIME-2)%FILTER_PRIME,7,7,3,FILTER_PRIME-1,7,7,7,7,7,7,7,7,7,7,7,7};',s)
Path('work/7790_twentyone_unit_arithmetic.hpp').write_text(prologue+s)
s=Path('work/7191_fifteen_unit_stream_IO.hpp').read_text().replace('7190_fifteen_known_unit_arithmetic.hpp','7790_twentyone_unit_arithmetic.hpp').replace('15*8','21*8').replace('i<15','i<21');Path('work/7790_twentyone_unit_stream_IO.hpp').write_text(s)
print('MINIMAL_S21_ARITHMETIC_AND_IO_WRITTEN')
