from pathlib import Path
import hashlib,json
out=[]
for old,new in [('8014_protected_source_E_RAW_output.cpp','8088_protected_source_E_compressed_output.cpp'),('8005_multi_source_unit_RAW_output.cpp','8088_multi_source_unit_compressed_output.cpp')]:
 a=Path('work/'+old).read_text();i=a.index('struct RawImageWriter{');j=a.index('\nvoid writecol',i);b=a[:i]+'#include "8083_compressed_inherited_FD_writer.hpp"'+a[j:];Path('work/'+new).write_text(b)
 out.append(dict(original=old,clone=new,all_bytes_outside_output_writer_identical=True,original_sha256=hashlib.sha256(a.encode()).hexdigest(),clone_sha256=hashlib.sha256(b.encode()).hexdigest()))
Path('work/8088_source_E_and_compound_G_compressed_source_diff_audit.json').write_text(json.dumps(dict(status='PASS_IO_ONLY_SOURCE_DIFF_NOT_YET_RUNTIME_VALIDATED',variants=out),indent=2)+'\n')
