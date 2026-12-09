from pathlib import Path
import json,gzip,shutil,datetime,subprocess
dest=Path('research/experiments/checkpoint_8214');dest.mkdir(exist_ok=True)
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));f=json.load(open('work/7937_discovery_S21_branch_chain.json'))
assert (c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(8,124)
assert c['active_raw_sha256']=='1c8cf3124ef6512517675b03fc23c24040c8c358625491d00833578a87a893e3'
assert(f['local_completed_unit_pivots'],f['local_source_AXPY_operations'])==(11,370)
assert json.load(open('work/8208_targeted_extractor_certificate.json'))['status'].startswith('PASS_')
g=json.load(open('work/8210_targeted_row_gcd_diagnostic.json'));assert g['gcd_one_rows']==39
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
summary='WIP792/正式791/完全分類OPEN。元full31 RAWf396/global160と凍結全source探索RAWa5ee/local11+AXPY370は不変。CLI既存認証失効（HTTPS401/SSH22 refused）後、接続済みGitHub Appでcheckpoint8201の同一tree fb41defをmainへexpected-head/force=falseでFF保存し、remote5faf/2026-11-07T10:43:41Zを確認。元local473はbundle保持、同一treeとGit commit実SHAの再構成を照合後localmainを整合、認証設定変更なし。8202拡張小N128項/degree16を全RAW2247に実行、628records/18926cells/NN16873154/unit0、39行すべてnonunitgcd。8205で安価なsource178（全437項）が34行のgcdcarrierと判明。8206同形signatureは全vector比例を仮定せず既知S21unit source shear101候補を構成、全NN+canonicalRAW previewで25件のみ受理、実E28/P/V/実子削除freshW/全hash/seal/snapshotでpool8/AXPY110/RAW32d294へ。さらに8209 carrier178に対するQQ多項式divisionで未知逆数なしの14source shearを独立Sympy照合、全component previewが14件すべて改善、実P/V/実子削除freshW後pool8/AXPY124/156源132行/NN16665137/RAW1333594371B/1c8cf3124ef6512517675b03fc23c24040c8c358625491d00833578a87a893e3。前checkpointからNN-208017/RAW-18154655B、三T全列不変、fresh knownunit0、fullR candidate86ops。8208対象限定extractorは独立SympyとwrongSHA/duplicate/empty拒否PASS、2048項/degree80/512selected cap。実cycle11から39行のsource55/1381/1470/216/178等200要求を抽出、195records/107066項、smallと合成758records、全39行gcd1。gcd1はQQ[k,tau]のunitideal証明ではない。cycle12後にはこのlarge記録の再bindingが必要。新単元や元全309三T0/一般L,B必要性は未証。PDFmain91/aux72は前checkpointの検証済み版を保持、今回原稿変更なし。全分類・独立監査・新規性OPEN。'
next_action='checkpoint8214のremote保存成功を確認・時刻記録後すぐ研究継続。現在ledger8121 pool8/AXPY124、physical discovery_8197_candidate_pool_cycle012_source_preconditioning_E_matrix.bin.zst、RAW1c8cf312.../1333594371B/156源132行/NN16665137、knownunit0。cycle12fresh_small_numeratorsとactualtargetselection8208を使い8208_nativeでlargeNs再抽出し全inputSHAをbindし直す。先の8210 largeNsはcycle11 RAW32d294にbinding、勝手に新SHAを書き替えて使わない。全39行small+largeNs gcd1（smallだけはnonunitgcd）なので、少数大Nsを含めた有界QQ ideal/持上げGroebner又は既知S21因子への飽和で単元恒等式を探索する。gcd1をideal1と混同しない。source178の小divisionは14全適用済み、同じpreview再実行しない。新positiveは独立Sympyのactual(q,e,N)恒等式・未知逆数なし・unitfactor認識→全NN/RAWpreview→実P/V/実子削除freshWでのみpromote。fullsource677凍結親/元full31/root6319/7437を保持、poolsource削減はfullmodule同値と呼ばない。最終は8143 compilerのfullprefix+pool回路→7947元full31全309三T0が必須。CLI既存認証は失効、GitHub AppのGitデータは同じrepoに成功。新8213 exact Git app checkpoint python/JSでlocalcommitの全新blob/同一treeをuploadしexpectedhead forcefalse FF、remotecommit実SHAを+0900等実metadataから厳密再構成し元localをbundle後同一tree main整合。認証変更/force/branch/PRなし。20分で新long停止、25〜30分remote checkpoint。'
p=Path('research/STATE.json');s=json.load(open(p));s['last_checkpoint'].update(kind='WIP792_pool8_AXPY124_exact_carrier_source_reductions_targeted_large_gcd1',summary=summary,next_action=next_action,archive=str(dest),remote_push_pending=True,save_status='checkpoint8214_connected_GitHub_App_force_false_FF_pending',execution_status='active_targeted_lifted_row_ideal_search_prepared',post_checkpoint_verified_progress=summary);s['migration_status']['local_exact_verification']=summary;s['migration_status']['local_repository']='main791_WIP792_fullsource11_candidatepool8_AXPY124';p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(now+' — '+summary+'\n\nNEXT\n'+next_action+'\n\n--- Previous checkpoint ---\n'+p.read_text())
(dest/'README.txt').write_text(now+'\n'+summary+'\nNEXT\n'+next_action+'\n')
def cp(p):
 if not p.is_file()or p.stat().st_size>20_000_000 or p.suffix not in ['.py','.js','.cpp','.hpp','.json','.jsonl','.txt','.gz','.bin']:return
 if '_matrix.'in p.name or '_bundle'in p.name or p.name.endswith('.bundle'):return
 t=dest/p.name
 if p.stat().st_size>100_000 and p.suffix!='.gz':
  with gzip.GzipFile(str(t)+'.gz','wb',mtime=0)as z:z.write(p.read_bytes())
 else:shutil.copy2(p,t)
for n in range(8202,8215):
 for p in Path('work').glob(str(n)+'_*'):cp(p)
for mask in ['8197_run_candidate_pool_source_preconditioner.py','8197_candidate_pool_cycle011*','8197_candidate_pool_cycle012*','8121_sparse_source_candidate_chain.json','8121_frozen_full_source_parent_ledger.json','7937_discovery_S21_branch_chain.json','8201_remote_save_receipt.json','8201_Git_commit_reconstruction_control.json','8201_final_remote_git_commit.json']:
 for p in Path('work').glob(mask):cp(p)
for p in Path('work/8121_candidate_source_pool_cache').glob('*'):cp(p)
print('CHECKPOINT8214_READY',len(list(dest.iterdir())),sum(p.stat().st_size for p in dest.iterdir()),flush=True)
