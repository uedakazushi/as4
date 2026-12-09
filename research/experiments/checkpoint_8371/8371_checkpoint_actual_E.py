from pathlib import Path
import json,gzip,shutil,datetime,hashlib,importlib
now=datetime.datetime.now(datetime.timezone.utc).isoformat();dest=Path('research/experiments/checkpoint_8371');dest.mkdir(exist_ok=True)
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(9,491)
x=c['cycles'][-1];g=json.load(open(x['future_GG_count']));assert g['full_E_verification_pending']is False and g['output_RAW_bytes']==3530182503
summary='WIP792/正式791/全分類OPEN。checkpoint8364はmain0e2af0e3a9788b9b9b5e6b68c806505a88ef2320/2026-11-07T15:41:00Z保存済。新actual cycle019 sourceE131本を221.106秒で完了、LLL単元の10構成源とzero210を保護した。P出力後の将来GG全canonical countは63.105秒で完了、旧NN35010458/RAW5428079700Bから新NN23166620/RAW3530182503Bへ両方厳密減、GG候補SHA2353080853cc6642859f802964698a5c23cc703160eabcbc033b7633d50554d3/tracec21dbaf7be65ca30af3b7daad7cf02f3d1a127d97903bc7473f3aed260529d27、matrixFD0。上限4GiB以内の条件を満たした後だけEを全V33.503秒/16769変更ZZ+1570不変成分→実childclose→freshW32.308秒/全18203cells/RAWhash/seal15→保護10実Ns+zero210再bind→8148snapshot→8143 fullR candidate105opsまで進めた。E後pool9/AXPY491/155源131行/NN17347949/RAW1623051667B/SHA7d32e30b74cc34f2a71806e268b4cbbbd81d575822b49f2b24968cf83f61e4bd、zstd757629502B。EでNN82221増を隠さず、GG後全体NN11843838/RAW1897897197B減で採用、Tは不変/非零。G10自体は未実行。元full31 f396/global160と凍結677源a5ee/local11+370は保持。main103/aux84にactualEと将来countの区別を追記、二Lua/変更頁実view/QA証明書参照。8355case3全literalRscalar/8354pureIntegerを新実成分に結び直したverified prefix8363あり、zero210は作業投影のみ零で元省略309座標zeroを仮定しない。保存済8365transfer重複26390563BはexactGitobject全byte照合とremote receipt/bundle保持後回収。全分類、一般L/B必要性、元full309三T0、独立監査/新規性OPEN。'
next_action='本checkpointをmainへApp forcefalse FFで保存し成功直後 .venv/bin/python work/8333_run_verified_compressed_zero_aux_direct_G27.py work/8363_candidate_pool_cycle019_source_preconditioning_E_verified_unit 3 work/8363_candidate_pool_cycle019_source_preconditioning_E_future_G10_count_outcome.json を開始。future3530182503Bは2–4GiBなのでcompressed、sourceA210/10AXPY/pivot17592186175744。actualP→全V→実childclose freshW→全RAW/physicalhash/seal15→8249pool-only snapshot→8143fullprefix compiler後だけpool10/AXPY501/154源130行へpromote。frozenfullparentは変更しない。新8328zeroaware kernelsと8334flag-aware loaderを使いdescriptor allows_zero_initial_pivot_entry true必須。物理reserve worst1.5GiB+64MiB、native時間/RSS768/NN60M/logical4GiB保持、上限拡張無し。G10完了後、fresh小Nsと全source_massから次の局所化単元/多項式ideal候補を選び、必要ならsourceEで係数抑制。次saveは成功15分から準備、20分newlong停止、25–30分以内にApp転送も含める。全元309三T0と元資料/S21unitbindingは最終7947で必須。正式791/分類OPEN、節目で終了しない。'
s=json.load(open('research/STATE.json'));s['last_checkpoint'].update(kind='WIP792_actual_protected_E_and_complete_G10_count_verified',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,save_status='checkpoint8371_App_FF_pending',execution_status='active_G10_next_after_save',current_PDF='main103_aux84_8369_verified',main_document_pages=103,standalone_WIP_method_PDF='work/8361_original_S21_short_integer_quotient_units.pdf',post_checkpoint_verified_progress=summary);s['migration_status']['local_exact_verification']=summary
Path('research/STATE.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT\n'+next_action+'\n')
def cp(p):
 if not p.is_file()or p.stat().st_size>20_000_000 or p.suffix not in ['.py','.js','.cpp','.hpp','.json','.txt','.gz','.bin','.tex','.pdf']:return
 if '_matrix.'in p.name or '_before_'in p.name or '_page'in p.name or '_transfer_'in p.name:return
 t=dest/p.name
 if p.stat().st_size>100_000 and p.suffix not in ['.gz','.pdf']:
  with gzip.GzipFile(str(t)+'.gz','wb',mtime=0)as z:z.write(p.read_bytes())
 else:shutil.copy2(p,t)
assert json.load(open('work/8369_PDF_QA.json'))['status'].startswith('PASS_')
for n in [8363,8368,8369,8370,8371]:
 for p in Path('work').glob(str(n)+'_*'):cp(p)
cp(Path('work/8361_original_S21_short_integer_quotient_units.tex'));cp(Path('work/8361_original_S21_short_integer_quotient_units.pdf'));cp(Path('work/8121_sparse_source_candidate_chain.json'));shutil.copy2('work/8365_transfer_remote_save_receipt.json',dest)
chunks=importlib.import_module('8366_chunk_large_exact_archive_artifacts').chunk_archive(dest);(dest/'exact_chunked_artifacts.json').write_text(json.dumps(chunks,indent=2)+'\n')
print('CHECKPOINT8371_READY',len(list(dest.iterdir())),len(chunks))
