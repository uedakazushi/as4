#!/usr/bin/env python3
"""Real chunk corruption/order and existing-certificate overwrite controls."""
import gzip,json,tempfile
from pathlib import Path
from fixed_certificate_archive import read_archive,write_new_archive

with tempfile.TemporaryDirectory(prefix='as4-certificate-',dir='/tmp')as tmp:
    root=Path(tmp);value={'weights':[str(pow(194827,i))for i in range(70)]}
    ordinary=root/'ordinary.json.gz';ordinary.write_bytes(gzip.compress(json.dumps(value).encode()));assert read_archive(ordinary)==value
    path=root/'split.json.gz';files=write_new_archive(path,value,chunk_bytes=100,single_bytes=100)
    assert len(files)>3 and not path.exists()and read_archive(path)==value
    manifest=Path(files[-1]);r=json.loads(manifest.read_text());first=root/r['chunks'][0]['filename'];data=first.read_bytes();first.write_bytes(bytes([data[0]^1])+data[1:])
    try:read_archive(path)
    except AssertionError:pass
    else:raise AssertionError('changed compressed chunk accepted')
    first.write_bytes(data);r['chunks'][0],r['chunks'][1]=r['chunks'][1],r['chunks'][0];manifest.write_text(json.dumps(r))
    try:read_archive(path)
    except AssertionError:pass
    else:raise AssertionError('reordered chunks accepted')
    try:write_new_archive(ordinary,value)
    except AssertionError:pass
    else:raise AssertionError('existing fixed certificate overwritten')
print('PASS_FIXED_CERTIFICATE_ORDINARY_AND_SPLIT_GZIP_ACTUAL_CORRUPTION_ORDER_AND_OVERWRITE_CONTROLS')
