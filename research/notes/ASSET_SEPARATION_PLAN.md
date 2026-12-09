# 計算資産の分離計画

2026-12-01。数学第471版・公表候補の状態を維持する。現行の工程は [STATE](../STATE.json)、移管と復元の実績は [検査記録](../../assets/migration/README.md)、利用手順は [資産 README](../../assets/README.md) を参照する。

## 1. 採用する構成と達成条件

2026-12-01、利用者から大川さんを as4-data に招待済みとの明示報告と、招待承認を待たずに資産移管を進める指示があった。再照会時の permission は none であり、本人の承認・取得は未確認である。**この招待の承認や本人の取得確認を MIG-001〜007 の停止条件にしない。** 実行者が保存先から全対象 bytes を再取得し、SHA-256 と固定参照・再現性を検証できれば、招待が未承認でも本体からの追跡除去と軽量化を進める。招待承認のみを理由に BLOCKED_SHARING としない。本人は承認までデータを取得できない可能性を明記する。非公開の維持、実行者の認証、immutable Release、他研究の固定参照、並行変更の保全、履歴切替に別途必要な明示許可と共同研究上の合意は従来どおり必須。招待承認と履歴切替の合意を混同せず、権限・共有設定を勝手に変更しない。

**非公開 `uedakazushi/as4-data` のReleases添付へ大きい計算資産を移し、`as4/main` には数学の本文・証明・コード・小さい入力定義・固定lockとprofileを残す。データrepoのGitには小さい目録と管理コードを置く。必要な検証を選んだときだけ、必要な資産を従来の相対パスへ同一バイト列で復元する。**

Release添付はGitのtreeとは別に管理されるため、通常のcloneで大容量資産を取得する必要がなくなる。利用者が作成した別repoで、データの版・タグ・保存を研究本文から分離する。二repoのGit接続とRelease API・CLIの認証は別々に実地確認する。共同研究者のデータrepoへのアクセスを自動付与済みと扱わない。[G1, G2]

移行後の「現行研究一式」は、main内の本文・コード・台帳と、その台帳が固定するRelease添付からなる。数学の理解・研究再開・取得方法の判断はmainだけで行えるようにし、計算の再現では台帳が指定する資産を取得する。旧会話・旧bundle・旧Gitコミットの取得を前提にしない。

完成条件は次のとおり。

- 新しい本体コピーで、研究方針の読取、`make context`、通常の `make check` が大容量資産の取得なしで動く。
- 組版に必要なTeX・書誌・図表を本体に保持し、組版のために計算資産全体を取得しない。
- 選んだ検証の全入力を台帳から復元でき、元ファイルのサイズ・SHA-256と一致する。
- 入力不足・認証失敗・破損を数学的なPASSや反例として扱わない。
- 本体の全branch/tagから、大きい旧snapshotへ到達しない。最終的なclone容量・起動時間・取得量は実測する。

数学原稿・有効な証明・反例・本質的な失敗理由を容量目標のために削らない。GitHub Actionsは使わない。初期 profile の外部資産は0件。実データ転送と通常 clone の実測は検査記録に置く。

## 2. 現状と目標

2026-12-01、main `cceaca20f3a8ab2608ba079b1db5fad11bbe657f` の全Git tree metadata（recursive、各 subtree の truncated=false）を集計。実体の全取得ではない。

| 場所 | パス数 | bytes |
| --- | ---: | ---: |
| research/experiments | 30254 | 3226474851 |
| research_inputs | 1474 | 2380911643 |
| certificates | 1636 | 1149011564 |
| work | 3225 | 87827056 |
| その他（全数学文書・コード等） | — | 31560536 |
| 合計 | — | 6875785650 |

gzip・分割圧縮データ約6.01 GB。四資産ディレクトリのソース拡張子 py/cpp/hpp/c/h/tex/md/sh/lua/js と split manifest、および16 KiB以下の残余ファイルを全保持する機械的試算では本体104777491 bytes。64 KiB基準なら167212306 bytes。256 KiB基準なら345778688 bytes。依存・ファイルシステム・追加目録・Git圧縮を含まない。**本体約100 MB、通常fresh full clone約200 MBを目安**にする。必要資産の削減によって数値を合わせない。既存の利用者実測は12.88 GB（.git 5.90 GBを含む）。

四ディレクトリ全域を移行候補とし、全パスを保持・外部化・再生成可能な除去に分類する。最初の二ディレクトリのgzip/parts（1118パス、3357771659 bytes）だけでは完了しない。コード・組版依存・小入力定義・全split manifestと固定hashを保持。H曲線の小source等も保護する。サイズ基準は候補選択のみに用いる。旧ログ・生成PDF等は必要依存と有用な内容を確認したものだけ整理する。

## 3. 本体と計算資産の境界

| 内容 | 本体に残すもの | Release添付へ移すもの |
| --- | --- | --- |
| 研究文書 | 方針、HANDOFF、STATE、CLAIMS、主原稿・独立稿、全証明、書誌、ノート | なし |
| `code/`・`scripts/` | 検証器、生成器、厳密演算、取得・確認の入口。codeは既測定約16 MB | 巨大な埋込み定数表が見つかった場合だけ個別に検討 |
| `certificates/` | 小さい証明書、主張の範囲・検証方法、hash、`.parts.json` | 大きい証明書・witness・gzip本体・全分割パーツ |
| `research_inputs/` | 問題定義、親参照、`archive_sources`、`pinned_sha256`を含む小さい定義 | 大きい行列、固定係数、高価な再生成・再開入力 |
| `research/experiments/` | 現行検証が直接読むsource・pivot・selection、最小再現コード | 必要な大容量入力・計算証拠・再取得困難な再開資産 |
| `work/` | 現行ノートへ統合した数学、必要な探索コードと小さい入力 | 再取得困難な大きい資産 |

旧ログ・旧説明・再生成物をそのまま外へ積み替えて「分離完了」としない。有用な内容を現行ノートへ統合し、依存がないと確認できたものだけを除外する。`WIP`・`checkpoint`・`work`という名前による一括削除はしない。

H曲線の直接 `archive_sources` 36本は合計177,694 Bであり、Python/C++のsource、pivot、selectionからなる。これらは従来パスのまま本体に残す。小さいsourceを外部化して取得処理を増やす利益は小さい。

## 4. 保存方式の選択

| 方式 | 判断 |
| --- | --- |
| **非公開 `as4-data` のReleases添付** | 採用する構成。利用者がrepoを作成済み。Gitは小さい目録・管理コードだけを持ち、資産版と研究本文を独立管理する |
| 同じ非公開as4のReleases添付 | 選択取得による軽量化は同等だが、現在は利用しない。保存先を二重化しない |
| 別Git repoをclone・submoduleで利用 | 初期案にしない。データ側のcloneと履歴肥大化を別途管理する必要がある。API選択取得型でも大きいblobの取得制限と履歴管理が残る |
| Git LFS | pointerによる分離は可能。clone時の自動取得、client、認証、容量・転送枠を追加確認する必要があるため第一候補にしない |
| 外部object storage・DVC | 大量更新や複数研究での共用が必要になった場合に再検討。今回、新しいサービスと運用を追加することを開始条件にしない |

GitHubのRelease専用資料では一つのReleaseは最大1,000添付、各添付は2 GiB未満である。[G1] 1,118ファイルを一つずつ一つのReleaseへ送らず、共通して使う資産を取得単位へまとめる。全データを一つの巨大archiveにもまとめない。

取得単位は一つの検証または共有依存群とする。既圧縮gzipの中身は変更せず、例えば無圧縮tarでまとめる。梱包単位は概ね64–256 MiB、1 GiB以下を実装上の目安とし、少量しか必要としない検証に大きい梱包を強制しない。この目安のために数学資産を削らない。共通資産は内容hashで共有し、同じ内容を各profileに複製しない。

### データ側は小さい新規履歴で始める

`as4-data` は小さいroot commitで初期化済みである。Release の添付とメンバーは固定目録に登録する。

ReleaseはGitタグに結び付く。`as4-data` は新しい小さい目録の履歴から始め、as4のforkや履歴ごとの複製にしない。データ用タグはその小さいcommitへ固定し、元の `source_commit` は由来の文字列としてRelease本文等へ記録する。現在のcatalog schemaに由来用fieldは設けていない。既存tagに対する `target_commitish` は無視されるので、未使用タグを使い実SHAを確認する。[G3]

資産用タグは数学成果の版番号とは別である。自動生成されるSource code archiveは小さいデータ目録であり、論文・証明・検証コードの正本は `as4/main` と説明する。

最初の下書きReleaseを作る前にrelease immutabilityを設定する。下書きへ必要な全添付を準備し、発行側の保存・hash検査後にimmutable Releaseとして確定する。`immutable: true` と実タグのSHAを確認する。[G4, G6] Draftをread資格情報で読めるとは仮定せず、**確定後かつ元データの除去前**に研究実行環境から再取得する。

現在の登録器は既存Release添付の取得・hash照合に加え、Release APIの `draft: false` と `immutable: true` を確認した場合だけ目録へ登録する。固定設定・転送を実行環境で確認した範囲は検査記録に示す。発行側で登録できたことから、別の研究実行環境や全利用者の認証を推定しない。二repoのGitアクセスだけでRelease upload/downloadまで認証済みとは推論しない。

## 5. 台帳・取得器・検証単位

次の台帳と入口を使用する。

| 場所 | 役割 |
| --- | --- |
| `as4-data/catalog.json` | 発行済みの固定資産の目録。元パス、サイズ、SHA-256、Release・assetの識別子、梱包内の位置 |
| `assets/lock.json` | 本体が使う資産版を目録から明示的に固定する。可変catalogをそのまま実行入力の正本にしない |
| `assets/profiles/*.json` | 必要な資産IDと、引数まで含む既存検証コマンド。profile間依存は未実装 |
| `scripts/assets.py` | `plan/check/fetch`、目録からlockへの明示pin。必要分取得、同一bytes復元、入力完備の検査 |
| `as4-data/scripts/catalog.py` | 目録の検査と、Release添付の再取得・hash照合を経た登録 |

台帳の正規情報は一か所に置く。profileは資産IDを参照し、STATEと別の研究キューにはしない。移行時に実ファイルをstreamingで読み、SHA-256を計算する。既存のGit blob IDからSHA-256を推測しない。

取得先はrelease ID・asset ID・サイズ・SHA-256で固定し、可変の `latest`、単なる `main`、期限付きdownload URLに依存しない。APIのdigestが得られた場合も、独立に計算したSHA-256と照合する。[G2] lock自身を含む最終commitのSHAを同じlockへ埋め込む自己参照は不要である。

通常は一つの検証器、または少数の関連検証を一profileにする。`SEMISIMPLE-ATLAS-003` 全体に全資産を対応させると927検証分を取得し得るため、課題IDだけを取得単位にしない。

| profile案 | 用途 |
| --- | --- |
| `core` | 文書・context・通常check。大容量計算資産の取得なし |
| `tangent-open` | 実装済み。接線の既存二本の小検算はコードとSymPyだけを使う。新しい検証器の追加時は依存を確認する |
| `verify-current`（後続の登録対象） | 既存の構造降下・Frobenius等の指定検証群。全分類の検証とは区別 |
| `first-i-h-closed`（後続の登録対象） | H曲線の厳密再実行に必要な全依存 |
| `all-registered`（必要になった場合だけ設計） | 全登録検証用。明示指定した場合だけ必要量を表示して取得 |

実装した操作例（初期の `tangent-open` は外部資産0件）：

```sh
python3 scripts/assets.py plan --profile tangent-open
python3 scripts/assets.py fetch --profile tangent-open
python3 scripts/assets.py check --profile tangent-open
```

`plan` は未取得量・必要空き容量・対象コマンドを表示し、取得や検証を実行しない。`check` は入力確認であり、数学的な検証成功ではない。

### 依存の取りこぼしを防ぐ

取得単位には「実際に読む・ハッシュする全ファイル」の依存閉包が必要である。共通archive readerだけを変えても、直接の `read_bytes()`、`gzip.open()`、importは救えない。最初の移行では従来パスへ復元し、検証器の入出力契約を維持する。

H曲線wrapperは36の直接archiveを含む `pinned_sha256` の914件を実際に開く。内訳はcode186・proofs77・certificates79・research_inputs138・experiments434であり、親入力と二つの `source_hydration_inputs` もたどる。36本だけを取得した試験を完全再現としない。既存pinを減らす最適化は、資産の分離とは別の証明・検証課題とする。

`.parts.json` と全 `.partNNN` は一組として扱う。元は存在しないlogical `.gz` を新設して既存readerを迂回せず、各part・連結gzip・展開後内容の既存検査を保つ。既存のJSON整形・改行・gzipの再圧縮・出典SHAの一括置換は行わない。

## 6. キャッシュと計算結果を混同しない

取得した梱包は内容hashごとの不変キャッシュへ置く。サイズとhashを確認した一時ファイルだけを採用し、指定された元パスへ独立コピーまたは書込み時に分離されるコピーとして展開する。archive内の絶対パス・親への遡及・未登録メンバー・リンクによる逸脱を受け付けない。

H曲線wrapperなどは `certificates/` のファイルを実行時間を含めて上書きする。**不変キャッシュと作業ファイルをhardlink・書込み共有symlinkで結ばない。** 固定出力を書き換える検証は、一時的な再実行用ツリーへ必要ソースと入力をコピーして走らせる。`Path(__file__).resolve()` が元repoへ戻らない配置を確認する。先例は `code/verify_first_I_parent_replay.py`。

新しい計算出力は `build/` 等へ分離して保持し、固定証明書の更新は別の登録操作とする。検証が成功しただけで正本の期待値や資産lockを更新しない。再実行の時間・機械情報を含むJSONについては、輸送のbytes一致と数学的な比較の対象を分ける。

新規・更新した必須証拠を外部資産に置く場合、固定資産への登録、実行側read資格情報での再取得確認、lock更新が完了するまで未確定WIPとする。その証拠に依存するCLAIMS・STATEの新しい数学的到達点を承認するgateは、本体または登録済み固定資産から証拠を解決できることを要求する。WIP自体の保存と数学的進展の確定を分ける。

不足・認証失敗・hash不一致・未登録依存は非零終了し、例えば `BLOCKED_INPUT` と理由・不足資産・未実行コマンドを表示する。数学的な失敗・反例、全体のPASS、数学的な無進展として扱わない。既存927検証と有限予算・停滞gateは保ち、小profileの成功を全gateの成功へ読み替えない。

## 7. Cloud Codexへの組込み

実際の環境設定・公開状態・clone方式は今回確認していない。repo内の `CLOUD_SETUP_STATUS_ja.md` は、二repoのsetup契約と実確認範囲を記す。README・AGENTS・START_CODEX・`scripts/cloud_research_start.py` から、両repoを選んだ環境で最新方針と具体的命題へ進める。初期setupは依存とcore・接線の小検算であり、全927検証や入れ子のCodexを起動しない。現在の環境が現行方式かLegacyかも実環境で確認する。[O1, O2]

| 環境 | 分離後の運用 |
| --- | --- |
| 現行Cloud環境（Install script / Start skill） | Installは依存とcoreだけ。必要profileは作業時に選択取得する。台帳のhashを実行前に確認し、repoの自動refreshがinstallを再実行するとは考えない。準備済みfilesystemに全資産を含めて再配布しない |
| Legacyのsetup / maintenance方式 | setupで必要profileを準備する。secretはagent段階へ残る前提にしない。maintenanceで使用可能な認証は実環境で確認し、不足時はprofileを準備した新しい環境で開始する |

現行Cloudのnetwork secretは、許可したHTTPS先でproxyが資格情報を代入する方式で、setupとtaskの双方で利用できる。[O1] これを使える場合は、各利用者自身のas4-data読取資格情報により必要分を取得する。環境へドメインを許可しただけではGitHubの権限は得られない。

実行側はasset downloadのContents read、発行側はwriteを用いる。GitHub connectorの接続がshellのCLI/API認証にも使えるとは推論しない。取得先のAPIとredirect先を実測し、必要なhostだけを許可する。認証付きAPIの200/302両方へ対応し、別hostへ資格情報を転送しない。[G2] 秘密や期限付きURLをrepo、キャッシュ、ログへ保存しない。

既存の `scripts/cloud_codex_setup.sh` はcheckout済みrepoの依存導入とsmoke確認を行うため、これを変更しても既に行われた初回取得は取り消せない。main自体から大容量データを外す設計を先に完成させる。

最終移行後は、旧大容量 `.git` や復元済みデータを含まない小さいfilesystemで環境を再準備・再公開し、**新規タスク**で確認する。現行Cloudは新規タスクが公開済みfilesystemを使い、既存タスクは自分の状態を保持するため、既存タスクの継続だけを軽量化の検証にしない。[O1]

## 8. 実施順序（詳細は MIG-001〜007 の実行指示）

この表の段階0〜6は実装上の補助。完了条件と一回限りの履歴切替権限は [実行指示](../../prompts/ASSET_MIGRATION.md) を優先し、全4ディレクトリと現在の必要依存を扱う。

| 段階 | 行うこと | 次へ進む条件 |
| --- | --- | --- |
| 0. 実転送の入口 | 正規の認証で小さい実資産を保存・binary取得する。実際のCloud環境でread経路も確認する | metadataの取得だけでなく、実bytesのsize・SHA-256が一致する |
| 1. 候補と依存の確定 | 最新headのmetadata、初期1,118候補、同一blobの別パス、保護するsource・組版依存を対応させる | 移すパス・残すパス・依存・hashの一覧が一意に定まる |
| 2. 小さな実装と試験 | 台帳、取得器、profile、通常checkへの構造確認を実装する。単一gzip、全split、代表検証を試す | 資産のないコピーから必要分だけ復元でき、欠落・破損を拒否する |
| 3. 初期約3.36 GBの保存 | as4-dataの小さい目録commitからRelease下書きを作り、梱包・upload・全対象の取得hash照合・immutable確定を行う | 全対象bytesの保存・再取得を確認し、実行側read認証でも代表検証が動く |
| 4. 現行treeから分離 | 検証済みの正確なパスだけGit追跡から外す。台帳と元パスへの復元、ignore、bundle生成を整合する | 原稿・コード・残す入力の同一性、台帳の完全性、coreと選択検証を確認 |
| 5. 残りの大容量資産 | 実験・workの未測定metadataと大きいJSON等を、依存に沿って順に処理する | 不明な独自内容を捨てず、現行ノート・source・資産の置場が定まる |
| 6. 履歴と環境の最終切替 | 小さい祖先だけの本体snapshotへlease付きで切替え、全branch/tagを確認。Cloudを小さいfilesystemから再準備する | 新規clone、新規Cloudタスク、選択取得、hub更新を実測・確認 |

段階0でbinary転送が通らない場合は、その認証・ネットワーク条件を解決するまで元データを外さない。現在の接続済みGitHubツールはソース・Git objectの操作を利用できるが、Release添付のupload機能は公開されていない。元repoの小さいgzip一つはbase64取得で元blobとSHA-256を照合した。Release側の保存・取得と実際のCloud認証は未実証である。先に全資産を梱包したり、参照を書き換えたりする作業を開始条件にしない。

段階0の試験Releaseも第4節のas4-dataの小さい目録commitを使い、本体の旧履歴を持ち込まない。試験には現在必要な小さい実資産を使い、移行後の台帳からも参照できる保存単位にする。

既存の完全な作業コピーが使える場合は `git ls-tree -r -l HEAD` で全パス・mode・blob・サイズを一度集計する。なければ取得済みmetadataを再利用し、不足する枝だけを調べる。本文は参照関係が曖昧な箇所だけ読み、移すbytesのhashは転送時にstreaming計算する。全履歴のcloneや全証明の再読は不要である。

技術試験の候補は、単一gzip `certificates/first_I_D4_all_closed_exclusion.json.gz`（123,529 B）と、`research_inputs/first_I_diagonal_general_quadratic_parent_rs_verified495_Pf_rows.json.gz` の4パーツ（合計66,491,819 B）。前者の数学検証器は親検証を呼び、実行時間が短いとは限らない。転送試験、splitの完全性試験、数学的再実行を別に記録する。H曲線の914pinを持つ大きいprofileは後続の互換性試験とする。

### 最終履歴切替の条件

現mainからファイルを削除する通常commitだけでは、祖先の大容量blobが残る。最終本体commit Lは本体の小さい初期root等だけを親とし、大きい旧snapshotを親にしない。データ側のReleaseタグも小さい目録commitだけを指す。旧履歴を残す予備branch/tagは作らない。

切替直前にmainを再読し、期待する旧headを指定して更新する。並行変更があれば、その内容を軽量treeへ統合してから候補を作り直す。大きい旧mainをmergeして履歴を戻す方法で競合を解消しない。成功後は旧作業コピーの未反映編集だけを移し、新しいコピーから再開する。

移行対象の元blob IDも最新headで再照合する。同じパスが並行更新されていたら、その新しいbytesの保存・復元確認と台帳更新をやり直し、古い保存済みデータを理由に新しい入力を削除しない。

段階4・5の途中は、treeから外しただけでfull cloneが小さくなったとは報告しない。最終履歴切替は実行指示に従って全必要依存・他repoの固定参照・並行変更を確認し、ユーザーの明示許可と共同研究上の合意が揃う場合に限定する。通常運用へ戻った後の再肥大化は、データのGit追跡を検出する確認と、確定済み資産への台帳参照で防ぐ。

## 9. 検証範囲と既存ツールの変更

元資産を外す前に、移行対象全ファイルのsize・SHA-256と元パスへの復元を照合する。これはファイル保存の検証であり、全数学検証器の再実行とは別である。数学的な試験は、単一gzip、split、親入力・hydration、出力上書きの各契約を代表する検証を選び、既存の資源制約を維持する。

最低限の試験には、空キャッシュ、既存キャッシュ、選択資産だけでのoffline実行、欠落したchunk、破損したchunk、未登録の追加依存、異なる内容の既存ファイルとの衝突を含める。取得不能や不足時に必要条件を飛ばす経路を作らない。

今回の実装では起動と取得の入口を追加し、既存の数学検証・管理gateを保持する。実体移行に際して変更する既存箇所は限定する。

- `make context` は取得・全hash検査を追加せず、課題と必要profileへの入口を表示する。
- `check_project.py` の通常checkは文書・スクリプトと台帳構造を確認し、計算資産の全取得を要求しない。
- 既存の数学検証と `research_cycle.py` の実行前に入力の完備を確認する。全927コマンドを登録したgateの範囲を勝手に縮めない。
- `build_research_bundle.py` は現在 `git ls-files` を基礎とするため、外部化された資産を明示profileで収録できるようにする。ソースだけのbundleは外部取得の必要を明記し、必要時の持出し用bundleは指定依存を含めてhashを検査する。定常的なZIP作成へ戻さない。
- GitHub上で削除後のファイルへ直接向くMarkdownリンクは、資産台帳・取得方法への案内へ変更する。計算時の元パスを保つことと、Web上のリンクが生きていることを別に確認する。`.json.gz` 等の実体を同名の小さいpointerファイルに置き換えて既存hash契約を壊さない。
- `--inventory` はGit本体と外部資産の未取得・取得済みを区別する。両者を混ぜて容量の改善を報告しない。

他研究の旧 `source_commit` は由来として保持する。`nc-cubic-classification` の参照204レコードは現行の同名ファイルと同一blobであることを確認済みである。分離対象に入るものには、同じ元パスとSHA-256で取得できる台帳の入口を付け、固定hashを変更して検証を通さない。

## 10. 現在の整備状態と移行完了の報告

下表は移管時の検査項目である。ローカルで確認した実施結果は検査記録に示す。分離後の新規 Cloud タスクおよび Cloud 環境の実公開の確認は別手順とする。

| 観測項目 | 完了の判断 |
| --- | --- |
| 本体の研究内容 | 原稿・証明・数学的到達点・必要コードが保持されている |
| 資産保存 | 対象全ファイルの元パス・size・SHA-256と、Releaseからの取得が一致 |
| 選択取得 | 対象profileに必要な集合だけを取得し、未取得量を表示できる |
| 再現 | 実行した検証名・結果・資源制約を明記。全面再実行と区別 |
| 履歴 | 全branch/tagの到達可能性を確認し、大きい旧snapshotを保持するrefがない |
| 利用環境 | 新規cloneの実容量・転送量、新しいCloudタスクの準備時間・取得量を測定 |
| 公開・共有範囲 | 非公開repoと既存の共同研究の閲覧範囲に従い、各実行者の取得を確認 |
| 再開先 | README・研究方針・計算ガイド・共有hub・個人hubを、実際に完了した範囲へ更新 |

GitHubの `size` 欄とサーバ側の到達不能object回収は別に観測する。GitHubの表示だけを切替成功の判定にせず、物理容量の削減率は実測できた範囲だけ報告する。

## 11. 参照した一次資料と確認範囲

公式仕様は2026-11-29に確認した。実装時に変化があれば再確認する。

- **G1:** [GitHub — About releases](https://docs.github.com/en/repositories/releasing-projects-on-github/about-releases)。添付数・サイズ、閲覧権限、Gitタグとの関係。
- **G2:** [GitHub — Release assets REST API](https://docs.github.com/en/rest/releases/assets)。read権限、asset ID、size・digest、binary取得の200/302、raw binary upload。
- **G3:** [GitHub — Releases REST API](https://docs.github.com/en/rest/releases/releases)。既存tagに対する `target_commitish` の扱い、draft、公開、識別子。
- **G4:** [GitHub — Immutable releases](https://docs.github.com/en/code-security/concepts/supply-chain-security/immutable-releases)。添付とタグの固定、下書きで全添付を準備してから確定する手順。
- **G5:** [GitHub — About large files](https://docs.github.com/en/repositories/working-with-files/managing-large-files/about-large-files-on-github)。大きいbinaryをReleasesで扱う方法。
- **G6:** [GitHub — Preventing changes to your releases](https://docs.github.com/en/code-security/how-tos/secure-your-supply-chain/establish-provenance-and-integrity/prevent-release-changes)。immutability設定は将来のReleaseへ適用されるため、下書き作成前に設定する。
- **O1:** [OpenAI — Cloud environments](https://learn.chatgpt.com/docs/environments/cloud-environments)。Install script / Start skill、準備済みfilesystem、repo refresh、network secret、再公開後の新規タスク。
- **O2:** [OpenAI — Codex Cloud (Legacy)](https://learn.chatgpt.com/docs/environments/cloud-environment)。checkoutとsetup、maintenance、setupに限定されたsecret。

現行の実行結果は検査記録で確認する。
