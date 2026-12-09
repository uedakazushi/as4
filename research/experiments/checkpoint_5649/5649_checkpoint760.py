from pathlib import Path
import json, hashlib, datetime, shutil, gzip

slug = 'scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_finite_open_exclusion'
inp = json.load(open('research_inputs/' + slug + '.json'))
for p, h in inp['pinned_sha256'].items():
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == h, p
assert len(json.load(open('research/CLAIMS.json'))['claims']) == 760
now = datetime.datetime.now(datetime.timezone.utc).isoformat()
summary = ('Formal760 COMPLETE: all original triple-cubic coefficient branches '
    'x³=y³=27, xy=9 have NO Punit/rank6 candidates at every closed E(t²)!=0, '
    'E primitive squarefree integer degree75 and E(9)!=0. Both Nak signs; no marked-chart, '
    'Sunit, V11unit or old-three-linear assumptions. Exact all1365-row x6 polynomial '
    'membership and all56 cubic coefficient identities, 339pins/native21.547s PASS. '
    'CLAIM760 integrated; ALLthree LuaLaTeX/PDF rebuilt and matching47/1344/1341 pages. '
    'Stable references, blank authors, hboxes0/3/3; ACTUAL notes1260–1263 and plan5–7 '
    'images viewed, no layout fault. Independent audit/novelty/fullAS4 remain OPEN.')
next_action = '''Continue761 full closed triple-cubic curve coverage, without stopping at this milestone. E75 factors exactly into degrees[1,1,1,1,1,2,7,11,50]: tau,tau+4,tau-4,tau+16/7,tau-2,H=61tau²-106tau-312,q7,q11,q50. Exact factor/reconstruction work5644 JSON. tau0 already empty by750, tau4 outside balanced stratum; tau6 IS ALREADY COVERED by760 (oldAA1 singularity cancelled). Do not infer AS obstruction from E factors.
Work5646 selects SECOND1122square AA2, positive det104/182 mod193 at roots113/111 of irreducible q50/q11; avoids BOTH large artifact factors. It is a selection only, not a completed generic source identity. Work5647_triple_tau_second_samples.py builds original fresh760 model, six known L targets, exactQQ Dixon and ALL1360 nonzero row check each point; raw point files work/5647_tau_second_samples LOCALONLY. Bounded timeout110 chunks, one sampler only. Current ~37+ samples, target210; AA2 tau2 singular, skiptau4 only. ~2.5sec/point, denominators~900bits at tau40. Resume in chunks after current session finishes. Need QQ(tau) YY2 literal certificate: adapt5634 modular denominator CRT (six maxden probes) to5647 data; sufficient samples ~200+; adapt5638 integer Lagrange NN=YY*D, NN degree guess Ddegree+10, heldout exact; then adapt5639/all1365 polynomial coefficient identity. Raw samples/chunks LOCALONLY, final compressed witness source may be archived. Same verified760 L and cubic90 coefficients may be reused. Expected gcd E1/E2 removes degree61 factors, but must prove ALL original polynomial rows, not just selected rows or generic rank assumptions.
Then remove q7 cubic40minor artifact with alternate QQ(tau) 40x40 solve of56x90 restricted cubic membership, choose minor unit at q7. H2 comes from L first6-column RREF chart: regularize full row span at H roots; transformed membership may cancel poles. Remaining rational tau -4,-16/7,2 may require direct original QQ(sqrt(tau)) Macaulay via rational realification/Dixon and full row checks, derive actual special L and cubic identity or growth/existing AS; do not presume empty.
Permanent760 code first_I_triple_cubic_finite_open_exclusion.py, proofQBTO1–4, own339pins immutable after push. 20.3MBcompressed polynomial witness in research_inputs. ALLt complete kernel54constant pivots supplied by759. D75/NNmax81 all6732 polynomial coefficients verified, E constructed by denominator lcm/rad. Do NOT rerun old parent wrappers: seconds mutate certificates/transitive pins. Read-only constructors safe. Native FLINT .venv, make pdf with source /workspace/as4-tools/activate.sh. Full makeverify inappropriate. Main ordinary pushes only, no agents/PR/Actions/authchanges. User authorizes all checkpoints.
Already COMPLETE:750 entire firstI t0, mixed x=y0 t-axis allclosed,757 ENTIRE K deformation surface with AS iff Dmodel!=0/fullisoclasses/AutGm, generic three-parameter UNCONDITIONAL12point exhaustion QBGIG. Do not reopen. Full triple curve, full firstI closed tnonzero, II boundaries, III lambda8 planes, fullAS4 classification/audit/novelty OPEN. Last verified remote36c0b588751d513555e3badfcb053bbfd4edfb21 at06:35:16Z; this ordinary push resets30min checkpoint deadline. Continue research; do not ask for routine permission or finish at checkpoint.'''
p = Path('research/STATE.json'); d = json.loads(p.read_text())
d['migration_status'].update(remote_push='success_main_36c0b588751d513555e3badfcb053bbfd4edfb21_verified_2026-11-04T06:35:16Z', local_repository='main760_matchingPDF_plus_WIP761_second_certificate_samples', local_exact_verification=summary)
d['last_checkpoint'].update(kind='formal760_complete_matching_all3PDF', summary=summary, next_action=next_action, last_successful_push_at_utc='2026-11-04T06:35:16Z', remote_base='36c0b588751d513555e3badfcb053bbfd4edfb21')
d['last_checkpoint']['verification'].append(summary)
p.write_text(json.dumps(d, ensure_ascii=False, indent=2)+'\n')
head = now+' — '+summary+'\n\nNext: '+next_action+'\n\n--- Previous checkpoint ---\n'
for fn in ['README.md','research/HANDOFF.md','research/TASKS.md']:
    p=Path(fn);p.write_text(head+p.read_text())
dest=Path('research/experiments/checkpoint_5649'); dest.mkdir(exist_ok=True)
for i in range(5643,5650):
    for p in Path('work').glob(str(i)+'_*'):
        if not p.is_file() or p.suffix not in ['.py','.cpp','.txt','.json','.gz','.sing']: continue
        if p.stat().st_size>100000 and p.suffix!='.gz':
            with gzip.GzipFile(str(dest/(p.name+'.gz')),'wb',mtime=0) as out:out.write(p.read_bytes())
        else: shutil.copy2(p,dest/p.name)
(dest/'README.txt').write_text(now+'\n'+summary+'\n\nNEXT\n'+next_action+'\n')
print(summary)
