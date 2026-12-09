from pathlib import Path
import json,gzip,shutil,datetime,subprocess
dest=Path('research/experiments/checkpoint_8227');dest.mkdir(exist_ok=True)
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(8,127)
assert c['active_raw_sha256']=='15a977ae65eafa5dd2cd34912edb8b584312d682ebe8e984916a31e64cf2e86f'
for name in ['8216_lifted_row_ideal_certificate','8218_quotient_lift_certificate','8220_actual_zero_auxiliary_independent_certificate','8223_PDF_QA']:assert json.load(open('work/'+name+'.json'))['status'].startswith('PASS_')
failure=json.load(open('work/8224_current_unit9_count_outcome.json'));assert failure['status']=='BOUNDED_G24_FORECAST_FAILURE_NO_OUTPUT_PROMOTION'
assert 'COUNT_ONLY_CANONICAL_RAW_6GiB_GUARD_NO_MATRIX_STORAGE'in Path('work/8224_current_unit9_count_run.txt').read_text()
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
summary='WIP792/正式791/完全分類OPEN。前checkpoint8214はGitHub Appで同一tree18cfefe5をexpected-head/force=falseでmainへFF保存、remote/local bbcccb86df57f7b61dd637b298c956fc533556b4/2026-11-07T11:06:42.477520Zを確認、既存認証設定変更なし。元full31 RAWf396/global160と凍結677源RAWa5ee/local11+AXPY370不変。cycle12 RAW1c8cf3で選択大Nsを全再抽出し最新小Nsとbinding、39行のgcd1を同一入力で確認。8216は係数付きBuchbergerと既知S21因子飽和を実装、小例の単元/飽和/真のイデアル/改変拒否を独立Sympyで確認。ただし実39行は係数height又はtime上限で候補0、上限拡張せず別法へ。8218は実源1464の一次tau成分を商として一変数拡張gcdを計算し、差をその一次式で厳密除算して全二変数恒等式へ持ち上げる。五行c=8/3,4/3,16/3,16/9,32/15で源1382/55/1464の三NからU=(k+2)(2k+1)を合成、各係数合計551項。実parameterをtau=cに制限せず、未知因子を逆転しない。全五恒等式・実(q,e,N)binding・十五Rscalarを別Sympyで照合、properidealと既知SFを零にする商の拒否/tamper controls PASS。全RAW実走査で零と確認した源193を補助に第二恒等式から137544項/132行の源を構成、8067全源previewと132ZZ/knownunit確認。三項E28を実P/V/実RAW子削除freshW/全hash/seal/snapshotまで通し、現在pool8/AXPY127/156源132行/NN16802681/RAW1351187436B/15a977ae65eafa5dd2cd34912edb8b584312d682ebe8e984916a31e64cf2e86f、freshknownunit1、三T全列不変。第九単元Gaussのcountonly forecastは195.718秒でcanonical全RAW6GiB guard停止、空matrixFD0、実出力なし、Gauss昇格せず。一般基底の係数増大と巨大Gauss出力は別の限界として記録。原稿に持上げ補題と五実恒等式とguard failureを追記、main93/aux74の全変更4頁実view、最終overfull/glyph/ref/rerun0、著者空欄。fullR candidate86opsは元309三T0未検証、一般L/B必要性と完全分類・独立監査・新規性OPEN。'
next_action='checkpoint8227のGitHub App通常FF成功と時刻を確認後、そのまま研究継続。active ledger8121/cycle013、physical discovery_8222_candidate_pool_cycle013_zero_aux_E_matrix.bin.zst、RAW15a977.../1351187436B/156源132行/NN16802681、pool8/AXPY127、unit source193/word4294971424。元full31/凍結677源を保持。現単元のGauss countは6GiB canonicalguard失敗なので同じactualG9を試さず、guardを盲目的に広げない。五恒等式自体は独立検証済み、係数551terms/最大340digit程度。次は一次行word4294971424（tau4/3）の全実source Nsを対象限定抽出する：8208_nativeは512選択/2048項/degree80、156源×一行だけ指定し全inputSHAでbind。新source193は探索donorから除き、元の安い源を増やしたunivariate quotientの低次数係数Macaulay/QQ依存を使い、現3源Bezoutより小さい係数と全vectorDを探す。Nc1464=3tau-4、Fi=Ni(k,4/3)。共通既知SFimageを適切に扱い、恒等式を全QQ[k,tau]へ戻してU既知unitを別Sympy照合。tau4/3の実parameter制限ではない。新Dはzero205又は210でpreviewし、既存193のGGより安いか全NN/RAWで比較。既存193を置換するなら新旧donor係数の差によるprotected EでNN/RAW減を確認してからactualP/V/実子削除freshW。unitanchorなしでもzeroaux法有効。別法は非単元行での標的所属とkernel生成の正の補題8141、追加source subset等。現oldlarge8215/combined8217はcycle12 RAW1c8にbinding、E13後のSHAに勝手に変えない。過去候補unitはsource193から再合成済みなのでfullinput再走査なしでfresh扱いしない。8224counttraceは途中で不完全、未検証として保存。正の実PVW/全hash/snapshot後だけledgerpromote、subsetをfullmodule同値と呼ばない。最終8143 fullprefix+pool回路→7947元full31全309三T0/原資料/S21unitbinding必須。CLI token失効、接続GitHub Appの同一tree/期待先端forcefalse FF保存を使う。work8226 exactGitbridgeに本checkpoint専用receipt/bundleを保持、前8213/8201bundleを上書きしない。次成功保存20分以降新long停止/25〜30分checkpoint。'
p=Path('research/STATE.json');s=json.load(open(p));s['last_checkpoint'].update(kind='WIP792_five_exact_quotient_lift_units_pool8_AXPY127_G9_size_guard',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,save_status='checkpoint8227_connected_App_expected_head_force_false_FF_pending',execution_status='active_lower_cost_quotient_unit_search_next',post_checkpoint_verified_progress=summary,current_PDF='main93_aux74_8223_verified',main_document_pages=93,standalone_WIP_method_PDF='work/8223_original_S21_lifted_quotient_unit_identities.pdf');s['migration_status']['local_exact_verification']=summary;s['migration_status']['local_repository']='main791_WIP792_fullsource11_candidatepool8_AXPY127';p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT\n'+next_action+'\n')
def cp(p):
 if not p.is_file()or p.stat().st_size>20_000_000 or p.suffix not in ['.py','.js','.cpp','.hpp','.json','.jsonl','.txt','.gz','.bin','.tex','.pdf']:return
 if '_matrix.'in p.name or '_before_'in p.name or '_page'in p.name or '_transfer_'in p.name:return
 if p.name=='8223_PDF_changed_pages.json':return
 t=dest/p.name
 if p.stat().st_size>100_000 and p.suffix not in ['.gz','.pdf']:
  with gzip.GzipFile(str(t)+'.gz','wb',mtime=0)as z:z.write(p.read_bytes())
 else:shutil.copy2(p,t)
for n in range(8215,8228):
 for p in Path('work').glob(str(n)+'_*'):cp(p)
for mask in ['8121_sparse_source_candidate_chain.json','7937_discovery_S21_branch_chain.json','8121_frozen_full_source_parent_ledger.json','8213_transfer_remote_save_receipt.json','8213_transfer_reconstruction.json']:
 for p in Path('work').glob(mask):
  if '_transfer_'in p.name:shutil.copy2(p,dest/p.name)
  else:cp(p)
for p in Path('work/8121_candidate_source_pool_cache').glob('*'):cp(p)
print('CHECKPOINT8227_READY',len(list(dest.iterdir())),sum(p.stat().st_size for p in dest.iterdir()),flush=True)
