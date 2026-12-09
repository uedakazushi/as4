from pathlib import Path
s=Path('work/4437_prepare_minor_candidates.py').read_text();s=s.replace("for case,at in enumerate([2,3,5,7]):","prior=json.load(open('work/4437_minor_candidates.json'));used=set(k for r in prior['minors'][:2]for k in r['source_keys'])\nfor case,at in [(4,2),(5,fmpq(-4,3))]:")
s=s.replace('pow(at,e,p)','pow(int(at.numerator)*pow(int(at.denominator),-1,p)%p,e,p)')
s=s.replace("candidates.sort(key=lambda c:(c['degree'],(c['key']*([1,1103515245,2654435761,1234567][case])+case*17)%1000000007))","candidates.sort(key=lambda c:(int(c['key']in used),c['degree'],(c['key']*2654435761+case*17)%1000000007))")
s=s.replace('4437_minor_','4447_minor_').replace('4437_minor_candidates.json','4447_minor_candidates.json');s=s.replace("prior=json.load(open('work/4447_minor_candidates.json'))","prior=json.load(open('work/4437_minor_candidates.json'))");Path('work/4447_alternate_minor_candidates_impl.py').write_text(s)
