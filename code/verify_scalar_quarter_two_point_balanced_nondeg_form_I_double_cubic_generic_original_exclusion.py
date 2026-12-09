"""Fresh original-source generic double-root candidate exclusion."""
from pathlib import Path
import hashlib, json, sys, tempfile, time
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'code'))
from first_I_double_cubic_generic_exclusion import verify_generic_exclusion

SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion'

def main():
    started = time.monotonic()
    ip = ROOT/'research_inputs'/(SLUG+'.json')
    inp = json.load(open(ip))
    for p, h in inp['pinned_sha256'].items():
        assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest() == h, ('PIN_MISMATCH', p)
    for p, status in inp['parents'].items():
        assert json.load(open(ROOT/p))['status'] == status
    with tempfile.TemporaryDirectory(prefix='as4-original-double-') as folder:
        report = verify_generic_exclusion(ROOT, inp, Path(folder))
    report.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),
                  pinned_files=len(inp['pinned_sha256']), limitations=inp['limitations'],
                  seconds=time.monotonic()-started)
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print(report['status'], report['seconds'], flush=True)

if __name__ == '__main__':
    main()
