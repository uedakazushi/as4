# Cloudでの研究開始と確認状態

## 2026-12-01 公表前軽量化の実行入口

2026-12-01、利用者から大川さんを as4-data に招待済みとの明示報告と、招待承認を待たずに資産移管を進める指示があった。再照会時の permission は none であり、本人の承認・取得は未確認である。**この招待の承認や本人の取得確認を MIG-001〜007 の停止条件にしない。** 実行者が保存先から全対象 bytes を再取得し、SHA-256 と固定参照・再現性を検証できれば、招待が未承認でも本体からの追跡除去と軽量化を進める。招待承認のみを理由に BLOCKED_SHARING としない。本人は承認までデータを取得できない可能性を明記する。非公開の維持、実行者の認証、immutable Release、他研究の固定参照、並行変更の保全、履歴切替に別途必要な明示許可と共同研究上の合意は従来どおり必須。招待承認と履歴切替の合意を混同せず、権限・共有設定を勝手に変更しない。

二repoを既存Cloud環境に追加し、setupは従来の `bash scripts/cloud_codex_setup.sh` を使う。タスクでは [START_ASSET_MIGRATION_ja.txt](START_ASSET_MIGRATION_ja.txt) と [実行指示](prompts/ASSET_MIGRATION.md) を選ぶ。実行時のRelease upload/readbackと通常Git push権限、immutable設定、必要hostのアクセスを事前確認。Git clone権限とは別。設定UIや実認証を今回確認したわけではない。実行指示に従い安全条件が揃えば最終履歴切替へ進む。軽量化後の新規Cloud環境の再準備・Publishは設定操作が可能な場合のみ実施し、未実施なら明記する。

2026-11-29 / v2。現行の実行手順。Cloud環境の実際の公開状態を示す受領票ではない。

## 環境へ追加するもの

非公開の `uedakazushi/as4` と `uedakazushi/as4-data` を同じ環境へ追加する。as4は本文・計画・STATE・検証コードの正本、as4-dataは計算資産の目録・保存手順を担当する。通常は同階層の二checkoutを認識する。配置が異なる場合は `AS4_REPO_ROOT` と `AS4_DATA_ROOT`、または `--root` / `--data-root` で指定する。

Install時はas4内の `bash /実際の/as4/scripts/cloud_codex_setup.sh` を使う。開始ディレクトリにかかわらず、script自身のcheckoutを既定のas4とする。`--plan` は導入予定と確認範囲だけを表示する。as4-dataから開始する場合は同repoの `scripts/as4_entry.py` から正本setupへ進む。

setupは既存のDebian/Ubuntu依存導入、project-local `.venv`、pinned Python依存を維持する。GitHub CLI `gh` を導入しても認証やRelease権限を自動設定しない。非対応OSや導入権限がない環境では、環境管理方法で表示された依存を導入する。

## setupが確認すること

| 項目 | 既定setupでの扱い |
| --- | --- |
| Python/SymPy/python-flint | pinned依存を導入し、importとversionを確認 |
| core | 方針・STATE・検証入口・分類優先契約と、core profileのローカル入力 |
| tangent | 座標filtration障害と、有理点b=2の次数3・4・5の二つの小検算 |
| as4-data | catalog.jsonの認識状態を表示。欠落・不整合を認識済みにしない |
| 大容量入力 | 取得しない。必要な場合は選択profileを指定して非公開Releaseから復元 |
| Release認証 | read/writeとも未検証。checkoutできたことから推定しない |
| native・日本語PDF | 依存を導入するが、既定では実行確認しない |
| 全762検証・全原稿組版 | 実行しない |
| commit/push・hub更新 | 実行しない |

core/tangent profileに外部資産が不要なら、as4-dataの目録が未確認でも、その範囲の研究開始は可能である。データ取得経路全体の準備完了を意味しない。重い検証の入力が欠ける場合は対象を `BLOCKED_INPUT` とし、成功扱いしない。

実行記録は `build/cloud-codex/<実行単位>/report.json` に保存する。`readiness` のcore・tangent・native・publication・Releaseを別々に読む。記録のcommit・STATE hash・コマンドと現在のcheckoutを照合し、過去の報告を現在の成功として引き継がない。

必要時は `make cloud-smoke` でnative/Japanese-PDFの動作を明示確認する。`lualatex` が見つかるだけでは、format・日本語クラス・フォント・PDF生成を確認したことにならない。失敗したmodeはfailedのまま記録し、coreの成功で組版成功を代用しない。

## 完遂指示からの開始

環境をその環境で提供される手順で準備・公開した後、新規タスクで「as4の目標を完遂してください」と指示する。現在のエージェントは [START_CODEX_ja.txt](START_CODEX_ja.txt) と [AGENTS.md](AGENTS.md) に従い、`make cloud-start` で現在の方針・HANDOFF・promptへ進む。

cloud-startは読取専用の入口で、数学検証や別のCodexを起動しない。有限の実行枠で具体的な命題を進め、必要な検証、通常main保存、共有research-hub-okawa更新まで行う。完全分類、全validation gate、今回の小検算の範囲は区別する。旧版の第一形式課題や全件再検証を毎回の開始条件へ戻さない。

## 今回の確認範囲

2026-11-29にshell構文、Python構文、setupのplan表示、現行STATEに基づくstart入口を確認した。offline試験は、as4の資産処理8件・Cloud入口と通常検査10件・as4-dataの登録と入口11件の計29件が成功した。入口のfixtureは実際のpolicy・asset・接線コードを使い、762件を登録しても初期起動で実行しないこと、不足時に接線検証へ進まないこと、目録認識と認証の区別を確認する。通常検査はlockと全profileの構造を確認し、外部実体の全取得を要求しない。fixtureの依存version検査は代替している。

別途、作業用venvへrequirements.txtのSymPy 1.14.0・python-flint 0.9.0を実際に導入し、上の接線の二つのコマンドを実行した。filtration障害の再確認と、b=2における次数3・4・5の次元20・35・56が得られた。これは有限次数の確認であり、全次数の正則性や完全分類の証明ではない。作業用venvでの確認と、Cloud上のinstaller全体の成功は区別する。

実際のCloud UI設定・Publishと分離後の新規Cloudタスクは未実施。Local Codex での実Release取得・登録と検証は移管の検査記録を参照する。未実行を「環境構築済み」としない。大容量資産の分離状況は [分離計画](research/notes/ASSET_SEPARATION_PLAN.md) とasset lockを正本とする。

