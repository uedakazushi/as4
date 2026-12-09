"""Rebuild and verify the original candidate exclusion on the k+1 curve."""
from pathlib import Path
import hashlib, json, shutil, sys, tempfile, time
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'code'))
from first_I_double_cubic_resonant_exclusion import verify_resonant_exclusion

SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kplusone_curve_generic_exclusion'

def main():
    started = time.monotonic()
    ip = ROOT/'research_inputs'/(SLUG+'.json')
    inp = json.load(open(ip))
    for p, h in inp['pinned_sha256'].items():
        assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest() == h, ('PIN_MISMATCH', p)
    for p, status in inp['parents'].items():
        assert json.load(open(ROOT/p))['status'] == status
    scratch = Path(tempfile.mkdtemp(prefix='as4-double-kplusone-'))
    try:
        report = verify_resonant_exclusion(ROOT, inp, scratch)
    except BaseException:
        print('FAILED_NATIVE_REPLAY_SCRATCH_PRESERVED', scratch, flush=True)
        raise
    else:
        shutil.rmtree(scratch)
    report.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),
                  pinned_files=len(inp['pinned_sha256']), limitations=inp['limitations'],
                  seconds=time.monotonic()-started)
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print(report['status'], report['seconds'], flush=True)

if __name__ == '__main__':
    main()
