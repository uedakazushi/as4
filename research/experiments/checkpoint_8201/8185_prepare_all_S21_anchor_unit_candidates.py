"""Bind exact search candidates to fresh actual rows; independently check scalars."""
from pathlib import Path
import json, struct, sys, sympy as S, importlib
unit_weights=importlib.import_module('8182_known_S21_polynomial_weight_units')
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
search_file, fresh_file, prefix = sys.argv[1:4]
limit = int(sys.argv[4]) if len(sys.argv) > 4 else 4
search = json.load(open(search_file)); fresh = json.load(open(fresh_file))
assert search['input_raw_sha256'] == fresh['input_raw_sha256']
records = {(r['source'], r['word']): r for r in fresh['records']}
out = []; checks = 0
for C in search['candidates']:
    if C['unit_anchor_source'] is None:
        continue
    index = len(out)
    A = next(x for x in C['coefficients'] if x['source'] == C['unit_anchor_source'])
    wa = S.Poly.from_dict({(a,b): S.Rational(q) for a,b,q in A['polynomial_weight']}, (k,t), domain='QQ')
    info=unit_weights.decompose(wa.as_dict());assert info is not None
    qa=S.Rational(info['q']);anchor_powers=info['powers']
    assert S.Poly(qa*S.prod(f**e for f,e in zip(SF,anchor_powers)),k,t,domain='QQ')==wa
    raw = struct.pack('<IIII', 0x41533456, 21, 0, len(C['coefficients'])-1)
    total = 0
    for B in C['coefficients']:
        actual = records[B['source'], C['word']]
        assert (B['q'], B['e'], B['actual_N']) == (actual['q'], actual['e'], actual['N'])
        w = S.Poly.from_dict({(a,b): S.Rational(q) for a,b,q in B['polynomial_weight']}, (k,t), domain='QQ')
        N = S.Poly.from_dict({(a,b): S.Integer(q) for a,b,q in B['actual_N']}, (k,t), domain='QQ')
        total += w.as_expr()*N.as_expr()
        if B['source'] == A['source']:
            continue
        q, P = w.primitive()
        q = -q/qa*S.Rational(A['q'])/S.Rational(B['q'])
        e = [a-b-c for a,b,c in zip(A['e'], B['e'], anchor_powers)]
        assert S.cancel(q*P.as_expr()*S.prod(f**v for f,v in zip(SF,e)) + w.as_expr()/wa.as_expr()*S.Rational(A['q'])/S.Rational(B['q'])*S.prod(f**(a-b) for f,a,b in zip(SF,A['e'],B['e']))) == 0
        checks += 1
        raw += struct.pack('<II', B['source'], 1) + item(0, P.as_expr(), q, e)
    U = S.Poly.from_dict({(a,b): S.Rational(q) for a,b,q in C['target_unit_N']}, (k,t), domain='QQ')
    assert S.Poly(S.expand(total), k,t,domain='QQ') == U
    assert S.Poly(S.prod(f**v for f,v in zip(SF,C['target_known_S21_powers'])),k,t,domain='QQ') == U
    path = prefix+'_candidate'+str(index)+'_scalars.bin.gz'
    sha = save(path,raw)
    out.append(dict(index=index,input_raw_sha256=search['input_raw_sha256'],source_a=A['source'],pivot_word=C['word'],file=path,raw_sha256=sha,source_AXPY_summands=len(C['coefficients'])-1,source_support=len(C['coefficients']),unknown_polynomial_inverse_used=False))
    if len(out) >= limit:
        break
assert out, 'No S21-unit anchor: use protected E with actual zero auxiliary instead.'
Path(prefix+'_actual_candidates.json').write_text(json.dumps(out,indent=2)+'\n')
Path(prefix+'_independent_scalar_certificate.json').write_text(json.dumps(dict(status='PASS_EXACT_FRESH_ROW_UNIT_IDENTITIES_AND_LITERAL_R_SCALARS_INDEPENDENT_SYMPY',input_raw_sha256=search['input_raw_sha256'],search_file=search_file,fresh_file=fresh_file,unit_candidates=len(out),full_S21_coefficient_anchor_recognition=True,independent_donor_scalar_checks=checks,actual_source_records_match=True,unknown_polynomial_inverse_used=False,actual_module_operation_applied=False),indent=2)+'\n')
print('INDEPENDENT_ALL_S21_ANCHOR_SCALARS_PASS',len(out),checks)
