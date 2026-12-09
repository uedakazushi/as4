"""Preserve completed checks and the explicit user-requested pause; start no research job."""
from pathlib import Path
import datetime, gzip, hashlib, importlib, json, shutil

def write(p, obj):
    Path(p).write_text(json.dumps(obj, ensure_ascii=False, indent=2)+'\n')

now = datetime.datetime.now(datetime.timezone.utc).isoformat()
dest = Path('research/experiments/checkpoint_8447')
dest.mkdir(exist_ok=False)
chain = json.load(open('work/8121_sparse_source_candidate_chain.json'))
assert (chain['candidate_pool_completed_unit_pivots'], chain['candidate_pool_source_AXPY_operations']) == (11, 772)
assert chain['active_raw_sha256'] == 'f14f64248ebb9e7db172afc59f9e4f6153fbd2ffa133f568e49c5b47b1e9d70b'
assert chain['all_targets_zero'] is False
failed = json.load(open('work/8434_candidate_G12_count_outcome.json'))
assert failed['status'] == 'FAILED_PARTIAL_COUNT_ONLY_CANDIDATE_NO_OUTPUT_OR_FRONTIER_CHANGE'
assert failed['matrix_output_bytes'] == 0 and failed['returncode'] == 1
assert 'COUNT_ONLY_CANONICAL_RAW_6GiB_GUARD' in Path('work/8434_candidate_G12_count_run.txt').read_text()
for p in ['work/8441_formal_transport_independent_certificate.json', 'work/8442_formal_transport_actual_binding_certificate.json']:
    q = json.load(open(p))
    assert q['status'].startswith('PASS_') and q['actual_matrix_operation_applied'] is False
qa = json.load(open('work/8438_PDF_QA.json'))
for p, sha in qa['files'].items():
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == sha

summary = ('ユーザーの「切りの良いところで一旦止まる。その上でmainへpush」の指示による一時停止。'
           '正式主張791、WIP792、完全分類OPEN。検証済み候補行列は第11段のまま：'
           'source153/rows130/AXPY772/NN21640491/RAW3494322096B、SHA '+chain['active_raw_sha256']+'。'
           '第12段候補8431/case4の全費用見積り8434はcanonical RAW 6GiB guardで停止、'
           'matrix出力0、actualG12及びカウンタ更新なし。89列の費用ログは部分結果で全費用ではない。'
           '8441の補助係数変換は非単元pivotの独立Sympy比較とhash/role負例を通過。'
           '8442は実G10→E21→G11の全trace hashを照合し、旧G10のformal fill covectorを厳密復元。'
           '補助画像上のE21はP/V/実子削除freshW、更新156成分ZZ確認。'
           'これは現存行列の一行でも、新たな実行列操作でもない。'
           '現在の実row4144でprovider178/1419が零であることを全cell_sizesにbind。'
           '8440のinactive JSON lossless packingは全復元/SHA付き、active原本は保持。'
           'main109頁/aux90頁PDFは前checkpointの検証済みbyteから無変更。'
           'full31/global160及び凍結677源/local11+370は保持。'
           '元309座標の三標的0、一般L/B必要性、完全分類、独立監査、新規性は未解決。'
           '今回のpush確認後は研究計算を起動せず、ユーザーの再開指示を待つ。')

next_action = ('再開指示が来たときだけ実行する。まずmain/remote/未保存変更を確認。'
               'work/8379_prepare_G10_triangular_source_divisions.pyを新prefix8443へcopyし、'
               '入力をwork/8442_current_G10_fill_covector.jsonへ置換、Nc=k^2+k+1のsource178と'
               'source1419のtau三次Fで商K=QQ(zeta3)上の割算→QQへのlift→Nc残差厳密割算を行う。'
               '未知Nc/F逆元をRに入れない。これはformal covectorの縮約候補にすぎず、'
               '8095で現在の実f14全行列に対するsource EのNN/canonical RAW減少と全ZZを別途確認する。'
               'provider178/1419は実row4144で零なので、unitizer構成源を変更してもその行の分子は保てる。'
               'ただしDの全ベクトルは変わるため、旧DのG費用・部分89列費用・protected-D加算費用を再利用しない。'
               'actual Eは8380のcopyをloader8400/compiler8401へ対応させ、全P/V/実子削除freshW/hash/seal/snapshot後だけpromote。'
               'その後全8源の実row4144を8208で新SHAに再bindし、新しい全G12 countを実施する。'
               '6GiB超の同一候補をactualへ進めず、上限だけ拡大して反復しない。'
               '最終7947で元full31全309座標/三T=0と原資料S21bindingが必須。'
               '分類未完了。現在はユーザー指示による停止で、バックグラウンド継続・自動再起動なし。')

s = json.load(open('research/STATE.json'))
s.update(project_status='paused_by_user', updated_date='2026-11-08')
cp = s['last_checkpoint']
cp.update(kind='WIP792_user_requested_pause_after_G12_cost_guard_and_exact_formal_transport',
          summary=summary, post_checkpoint_verified_progress=summary, next_action=next_action,
          archive=str(dest), execution_status='paused_by_user_after_final_main_save',
          runtime_status='paused_by_user', user_stop_recorded_at_utc=now,
          new_formal_claim_count=791, claim_count=791, formal_claim_count=791,
          last_matching_PDF_claim_count=791, current_PDF='main109_aux90_8438_verified_unchanged',
          current_PDF_status='main109_aux90_8438_verified_unchanged', PDF_status='main109_aux90_8438_verified_unchanged',
          active_verification='none_user_requested_pause', main_document_pages=109,
          save_status='final_checkpoint_transport_receipt_required',
          remote_checkpoint_transport='GitHub App Git objects; expected-head, force=false main fast-forward',
          final_checkpoint_remote_receipt='work/8446_transfer_remote_save_receipt.json',
          background_research_running=False, automatic_restart_configured=False,
          G12_count_outcome='work/8434_candidate_G12_count_outcome.json',
          formal_covector_transport='work/8442_formal_transport_actual_binding_certificate.json')
# A commit cannot contain its own remote commit SHA. Keep the last independently verified
# SHA as historical evidence and refer to the separately verified final receipt.
cp.pop('remote_push_pending', None)
s['migration_status'].update(local_exact_verification=summary,
    scheduled_execution='not_configured',
    local_repository='main791_WIP792_candidatepool11_AXPY772_paused_by_user')
write('research/STATE.json', s)
intro = '# 2026-11-08 JST — ユーザー指示による一時停止・最終保存\n\n'+summary+'\n\n再開時の具体的手順：\n\n'+next_action+'\n\n--- 以前の記録（当時の継続指示を含む）---\n\n'
for name in ['README.md', 'research/HANDOFF.md', 'research/TASKS.md']:
    p = Path(name)
    p.write_text(intro+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT (only after a new user resume request)\n'+next_action+'\n')

excluded = []
for n in [8434, 8439, 8440, 8441, 8442, 8446, 8447]:
    for p in Path('work').glob(str(n)+'_*'):
        if not p.is_file() or p.suffix not in ['.py','.js','.cpp','.hpp','.json','.jsonl','.txt','.gz','.bin']:
            continue
        if '_transfer_' in p.name:
            continue
        if p.name == '8434_candidate_G12_count_trace.bin.gz':
            excluded.append(dict(path=str(p), bytes=p.stat().st_size,
                sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                reason='Incomplete failed-count intermediate trace, not a complete proof trace; retained locally, no promotion.'))
            continue
        target = dest/p.name
        if p.stat().st_size > 100_000 and p.suffix != '.gz':
            with gzip.GzipFile(str(target)+'.gz', 'wb', mtime=0) as z:
                z.write(p.read_bytes())
        else:
            shutil.copy2(p, target)
for p in ['work/8435_transfer_remote_save_receipt.json', 'work/8438_PDF_QA.json', 'work/8121_sparse_source_candidate_chain.json']:
    shutil.copy2(p, dest)
write(dest/'locally_retained_incomplete_intermediates.json', excluded)
chunks = importlib.import_module('8366_chunk_large_exact_archive_artifacts').chunk_archive(dest)
write(dest/'exact_chunked_artifacts.json', chunks)
write(dest/'archive_manifest.json', dict(status='EXACT_ARCHIVE_USER_PAUSE_NO_NEW_MATRIX_OPERATION',
    utc=now, files=[dict(path=p.name, bytes=p.stat().st_size,
                        sha256=hashlib.sha256(p.read_bytes()).hexdigest())
                    for p in sorted(dest.rglob('*')) if p.is_file()]))
print('USER_REQUESTED_STOP_CHECKPOINT8447_READY', len(list(dest.iterdir())))
