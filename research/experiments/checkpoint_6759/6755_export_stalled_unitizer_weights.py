from pathlib import Path
import json,hashlib
p=Path('work/6754_stalled_QQ_unitizer_scan.json');r=json.loads(p.read_text());source=Path('work/6750_parallel_global_L_continuation_factorized.bin');r['input_compact_source']=str(source);r['input_compact_source_sha256']=hashlib.file_digest(source.open('rb'),'sha256').hexdigest();p.write_text(json.dumps(r,indent=2)+'\n')
lines=[str(len(r['candidates']))]
for c in r['candidates']:
 lines.append(f"{c['word_row']} {c['target_parameter_monomial_packed']} {c['nonzero_weights']}")
 for w in c['weights']:lines.append(' '.join([str(w['source_key']),w['source_column_weight_QQscalar'],*map(str,w['source_column_weight_known_factor_powers'])]))
Path('work/6755_stalled_unitizer_weights.txt').write_text('\n'.join(lines)+'\n');print('exported',len(r['candidates']),'source-bound candidates')
