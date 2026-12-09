# AS4 公表前の資産分離・軽量化を一回の Cloud タスクで完遂する

2026-12-01 / 運用版12。正本は as4/main、実データの保存先は非公開 as4-data。数学第471版・公表候補 ready_for_coauthor_review を基準とするが、最新 main の後続成果を優先する。達成基準は research/notes/ASSET_SEPARATION_PLAN.md、状態は research/STATE.json の maintenance.asset_migration。これは数学分類や公表監査の再開ではない。

## 実行の契約
- 現在の agent 自身が、計画の再説明や小試験で止まらず、下記の全段階を順に実行する。入れ子の Codex、無限再試行、Actions は使わない。アクセス・実行時間・容量の上限は迂回しない。
- 目標は as4 の追跡ファイル約100 MB、fresh full clone 全体約200 MB（十進）。目安であり数学の証明・独自コード・再現性を犠牲にしない。データ repo の Git は目録と管理コードだけに保つ。
- 通常の main 保存は既存許可に従う。履歴の変更は、このタスクに対するユーザーの明示的な一回限りの許可と共同研究上の合意・権限が確認できる場合だけ、as4/main の最終切替に限定する。許可がなければ軽量 tree の通常保存まで進め、履歴切替だけ BLOCKED_HISTORY とする。ブランチ保護、認証、公開範囲や他の refs を勝手に変更しない。
- 途中で数学的疑義が見つかれば正確に記録し、根拠なく revision・主張ラベル・公表状態を変更しない。整理で主原稿 papers/as4.tex と必要な全証明を失わない。現行の927登録検証の削除・無意味化・期待hash更新でPASSにしない。

## 共同研究のアクセス保全

2026-12-01、利用者から大川さんを as4-data に招待済みとの明示報告と、招待承認を待たずに資産移管を進める指示があった。再照会時の permission は none であり、本人の承認・取得は未確認である。**この招待の承認や本人の取得確認を MIG-001〜007 の停止条件にしない。** 実行者が保存先から全対象 bytes を再取得し、SHA-256 と固定参照・再現性を検証できれば、招待が未承認でも本体からの追跡除去と軽量化を進める。招待承認のみを理由に BLOCKED_SHARING としない。本人は承認までデータを取得できない可能性を明記する。非公開の維持、実行者の認証、immutable Release、他研究の固定参照、並行変更の保全、履歴切替に別途必要な明示許可と共同研究上の合意は従来どおり必須。招待承認と履歴切替の合意を混同せず、権限・共有設定を勝手に変更しない。

## 実行順（MIG-001〜007）
1. **入口と実転送（MIG-001）。** as4 と as4-data の実 checkout・origin・最新 remote main、dirty/並行作業、容量、利用可能時間、Python/gh/Git/TeXを確認する。既存の完全 checkout を使い、再cloneしない。研究方針、両 AGENTS、共有hub、本計画と assets/README.md、as4-data README を読む。必要なら既存 setup を実行する。秘密を表示せず、正規の gh / GH_TOKEN / GITHUB_TOKEN / network secret で実行段階の GitHub API、upload、binary readback、main 保存の権限を確認する。immutable releases を先に確認する。実資産 certificates/first_I_D4_all_closed_exclusion.json.gz と四分割495 Pfaffian入力で小試験を行い、試験も最終台帳で利用する。権限不明のときは設定変更や公開で回避せず、read-only 棚卸し等の独立作業を進める。
2. **全資産の分類（MIG-002）。** git ls-tree -r -l -z HEAD などでパス・mode・blob ID・size を一度機械集計。主定理の740依存、現行927コマンド、全独立稿・Z周期性・外部利用先 nc-cubic-classification の as4_imports.json と固定 SHA を調べる。直接参照、動的構築、glob、import、pinned_sha256、archive_sources、source_hydration_inputs、分割manifest、出力を読み戻す検証を含める。全 TeX・書誌・必要図表・ソース・小定義・manifest は本体に置く。16 KiB超のデータを移す初期規則を使い、gzip等は小さくても役割で選別。名前/容量だけで捨てない。全追跡パスを keep / externalize / regenerate-or-remove（理由・根拠）に一意に対応させ、不明なものは保持または必要性未確定の固定資産として別扱いし、削除しない。旧ログ・中間出力を丸ごと別repoに複製しない。価値のある数学的メモを現行ノートへ統合する。
3. **資産登録と復元（MIG-003）。** 既存 scripts/assets.py、as4-data/scripts/catalog.py を利用・必要最小限拡張。依存群で64–256 MiB程度にまとめる（最大1 GiB目安、GitHub上限未満）、既圧縮ファイルの bytes は保持。tar の元パス・全member SHA-256、添付の SHA-256、サイズ、IDを固定。重複内容は可能なら共有し、別パスの復元も保証する。draft へ送る→全添付を実readback→publish→immutable=true の実確認→全member照合→catalog 登録・通常push・読み戻し→as4 lock pin の順。成功済み ID は再uploadしない。登録だけ/metadataだけ/ローカルキャッシュだけを保存確認にしない。失敗時は元ファイルを保持し、未登録分を明記する。全移動対象について実remote readback、元 bytes との一致を機械的に検証してから次へ。
4. **依存を接続して本体を軽量化（MIG-004）。** 選んだ検証名・コマンドから必要asset IDへ引ける入口を実装する。少数の用途別profileと機械的なpath→ID逆引き、動的依存を補う仕組みを用い、全927コマンドそれぞれが必要時に取得可能か確認する。通常check/context/組版は全資産取得不要。全件 verify は明示時のみ全必要資産取得（元gateを維持）。元パスに同一bytesを復元、書込み用コピーと不変cacheを分離。欠落・破損・認証・未登録依存は BLOCKED_INPUT。hashが変わる出力は別作業領域で実行。check_project.py、research_cycle.py、build_research_bundle.py、cloud_codex_*、Makefile、ignore、文書・外部参照を整合。旧コミットが消えても固定入力・証明の元bytesを復元できる移行対応表を、必要な出典だけに絞って置く。既存の SOURCE_COMMIT 等を一律変更しない。必要なら nc-cubic-classification の参照修正を、既存許可・適用指示・公開範囲を守って行う（公開repoに非公開資産を流出させない）。書込み不能なら正確な対応と障害を本体に保存し、旧参照を壊す切替は行わない。検証済みの対象だけ git rm --cached 等で追跡から外し、不要物は根拠確認後に整理。
5. **候補の独立検査（MIG-005）。** 軽量候補の全残存パス・外部化パス・除去理由の網羅性、数学ソースの保持、全固定hash、主張台帳と927コマンド、他repo依存の解決を検査。データなしの fresh 作業コピーで make context / make check / setup smoke / 全現行原稿とノート・方針の LuaLaTeX 組版を行う。空cacheから単一gzip・四分割495 Pfaffian（全495を再計算）・複雑な親入力（914 pin と hydration を含む）・出力上書き型の代表検証を選択取得して追試する。欠落、破損、衝突、offline、未登録を試験。重い数学全件の再実行は一律必須にしないが、移管した全bytesと全依存の解決可能性は必須。既存資源制約と代替証明を維持。
6. **履歴の最終切替（MIG-006）。** MIG-001〜005の合格、現在のremote先端と全参照の確認、旧SHA依存の保全、共同研究上の許可、明示的な一回限りの履歴改変許可が揃った場合にのみ実行。小さい初期root（実サイズを再確認）または独立rootを親にした軽量snapshotを作り、旧大容量snapshotを祖先に含めない。候補の tree が検証済み tree と一致することを確認。対象は as4/main のみ、明示した旧SHAに対する force-with-lease を一回だけ使う。並行先端変更時は中止して変更を統合・全差分再検証し、上書きしない。大きい旧履歴を残す remote backup branch/tag を作らない。既存他refは勝手に削除せず、残る大容量refがあれば容量達成の阻害として報告。as4-data とhub は通常commitのみ。公開・権限・タグの無断変更なし。旧作業コピーは未保存変更を救出後に新規cloneするよう明記する。
7. **実測と終了（MIG-007）。** 実remote main を読み戻し、通常の fresh full clone（partial/shallow/sparse ではない）を別ディレクトリで作り、追跡ファイル合計、du -sk . と .git、git count-objects -vH、到達可能な大容量blob/refsを測る。取得済みcache・buildは別計上。軽量環境を作り直す手順と、実行可能なら新規 Cloud タスクで検査。設定画面を操作できないなら未実施と明記。現行README、方針、HANDOFF、資産計画、検証記録、STATE.maintenance を現在形へ統合し、as4保存→共有hub→（植田側のみ可能なら個人hub）の順に保存して読み戻す。旧ログ・過去の工程記録を現行文書に累積しない。as4-data の実資産・catalog と as4 の lock が揃い、必要な再現経路・fresh clone が確認できたときのみ complete。達成容量・超過理由・未実行の検算・残存ref・外部参照・権限を別々に報告する。

## 一回の実行を最大限進める
15〜30分ごとまたは資産群ごとに、確認済み catalog を先に通常保存する。as4 は確定済みの台帳・指示・依存修正を通常保存する（最後の履歴切替とは別）。STATE.maintenance.asset_migration には完了段階・現在の障害・次の具体的操作だけを記す。入力/出力の作業用一時領域はGit追跡しない。予算や権限で完遂不能なら残存元データを保持し、確定済み成果を保存して停止する。新しいタスクを勝手に起動したり将来の成功を約束しない。完成と報告するための条件を緩めない。
