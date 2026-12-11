# AS4 — 四次元AS正則代数の分類

**共同研究：** 本リポジトリは大川新之介・植田一石の共同研究プロジェクトです。この表示は個々の論文の著者を確定するものではありません。

2026-12-09 / 運用版31。現行研究は第509版（分類本体第477版・モジュライ稿第31版）、未投稿です。研究の正本は `uedakazushi/as4` の `main` です。

## 最初に読むもの

[研究方針](research/plan_ja.tex) → [AGENTS.md](AGENTS.md) → [現行の再開先](research/HANDOFF.md) の順に読みます。主たる公表用原稿は **[papers/as4.tex](papers/as4.tex)** です。[分類の使い方](research/CLASSIFICATION.md)、[38参照の索引](research/CLASSIFICATION_ATLAS.csv)、[検証範囲](research/VALIDATION.md)から、必要な表示・証明・再現手順へ進めます。

`research/STATE.json` は現在の状態と課題の機械可読な正本です。次のコマンドは必要な入口と証拠パスを表示するだけで、検証や状態変更を行いません。

```sh
make context PYTHON=python3
```

分類用の `project_status=complete`、`next_task_id=null` は、指定範囲の分類定理が原稿にあることを表します。全既約成分・次元の定理も原稿上は完了し、`STATE.moduli.status=complete` です。現在の優先作業は公表準備で、数学的完了の記録と独立確認・外部公表を区別します。過去の「未完」「次」の記述を新しい課題として再起動しません。

## 公表に向けた現行計画

公表工程と終了条件の正本は[研究方針](research/plan_ja.tex)の「公表の目標と優先工程」です。[実行指示](prompts/PUBLICATION.md)と `STATE.publication.release_plan` から再開します。分類本体477・モジュライ31の主張を固定し、REL-001（公表主張と必要依存の確定）→REL-002/003（分類・277成分の独立点検）とREL-004（文献比較）→REL-005（本文・必須再現）→REL-006（共同研究者の確認と公表判断）の順に進めます。

既存の `ready_for_coauthor_review` とPUB-001〜006の完了は内部候補の準備記録です。外部公表可能性は新しい工程で別に判定します。主分類の推移依存748件には監査記録 `pending` が264件あり、記録不足と実質的な未点検をまず仕分けます。この数は誤りや証明欠落の件数ではありません。[確認範囲](research/VALIDATION.md)

主稿の完全分類には必要な詳論と証拠を伴わせ、モジュライ稿の全被覆・成分認定・重複除去は別に確認します。全成分の交叉、全ての部分twist像、全体の形式化は公表の必須条件に追加しません。第一週は作業範囲を確定し、核心の精読後に残り期間を再見積りします。外部公開・投稿は未実施です。

## 対象と主結果

先行研究との比較は、[主稿序論](papers/sections/as4-introduction.tex)と[一次資料比較](research/literature/CURRENT_COMPARISONS.md)に集約しています。Ingalls [arXiv:2612.06596v1](https://arxiv.org/abs/2612.06596v1)の部分分類、有限位数化、一般点の正則性と、本稿の全許容係数・全同型を区別しました。一般Hopf cocycleと一自己同型のZhang twist、同じ必要条件スキームにおける91族と277成分の違いも明記しています。

文献比較第4版は [MathSciNet・zbMATH Open と原典の対応表](research/literature/CURRENT_COMPARISONS.md) を付しました。主稿では Pym と Cassidy–Goetz–Shelton の表示を通常の同型で識別し、4変数符号型の11代数と3つの非可換射影スキームを対応させました。モジュライ稿では同じ整二次曲面商を持つ異なる族を比較し、Clifford twist と多項式 twist の判定につき先行結果への帰属を補いました。

**Ingalls v1で未認証の二正規形 $F_{71},F_{72}$ は、既存の位数八表示に明示同型であり、Koszul AS正則です。** [同定命題と証明](research/proofs/INGALLS_F71_F72.tex)は全分類・277成分を入力にせず、Sの九コロンのKoszul filtrationを用います。[元の表示からの厳密再計算](code/verify_ingalls_f71_f72.py)も通過しました。これは二正規形とその同型・twist像の結果で、閉包の全特殊点、Noether整域性、Ingallsの残る網羅性予想を解決する主張ではありません。文献比較のためのIngalls の $F_1,F_2,F_3,F_4,F_5,F_{10}$ と本研究の六成分との一致は[モジュライ稿](papers/as4-moduli.tex)の係数変換と[全36関係の検算](code/verify_ingalls_component_charts.py)にまとめています。三周期Ore枝の検算も[再現できます](code/verify_ore_literature_branch.py)。今回の論理点検と計算の範囲は[検証記録](research/VALIDATION.md)に分けています。

対象は標数零の代数閉体上、連結局所有限・次数一生成で、大域次元四、Hilbert級数 $(1-t)^{-4}$ の AS 正則代数です。有限階数の自由解消と二次性・Koszul性は既知の構造定理から従い、独立の追加仮定にはしません。

**任意の対象は、中山自己同型の四乗がスカラーとなる対象の、一回の次数付き自己同型 twist と次数付き同型です。**

中山の次数一への制限を $\nu_C$ とすると、$\nu_C^4\in k^\times I$ から半単純性と $\nu_C^{16}=I$ が従います。帰着先を七つのスペクトル型・38参照に選び、各参照の全許容係数で正則な六関係を与えます。$\mathcal T$ は、**表に対応する六関係の全許容係数族**です。七と38は同型類数・既約成分数ではありません。[短い主定理](papers/sections/as4-introduction.tex)・[精密な分類定理](research/proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)

表示の重複と全次数付き同型は、最終関係六平面に対する $(X\otimes X)R=R'$ で判定します。対象の関係平面は $\operatorname{Gr}(6,16)$ の $\operatorname{GL}_4$ 不変な可構成集合をなします。これは $k$ 点の対象と同型の記述であり、粗モジュライ空間や任意の基底上の平坦族の分類を主張するものではありません。標準単冪分解の中央化群公式は別の構造定理として扱い、任意の終端表示へ適用しません。[可構成性](papers/sections/as4-consequences.tex)・[標準単冪解除](research/proofs/UNIPOTENT_UNTWIST.tex)

発散零二次導分、三次式による中心拡大、Clifford–Ore型の共通式は複数の終端をまとめます。この三構成だけで全終端を尽くすものではなく、各族の許容条件と例外点は詳論に保持します。[共通表示とCY化の障害](research/proofs/TERMINAL_FAMILY_PRESENTATIONS.tex)

## モジュライの全既約成分

標数零の代数閉体上の標準14641型四次元二次AS正則代数について、通常の次数付き同型で飽和した関係六平面の被約閉包を扱う。 **全既約成分数は277**。次元24から15まで降順に **2、2、1、2、1、7、18、27、69、148** 成分である。 [全体定理と証明](research/proofs/MODULI_COMPLETE.tex)

一般射影自己同型群が正次元の成分は70、有限の成分は207。有限群部分では真の中山が非スカラーなら159、恒等なら14、負恒等なら20、二つの原始四乗根スカラーなら各7で尽きる。二重根・三単根の二基点族は、ともに第一形式の18次元成分に入る。各成分の一般族、一般群、有理商と商スタックの次元は [モジュライ稿](papers/as4-moduli.tex) と [機械可読の成分表](research/STATE.json) に収録した。

## 論文と研究資料の分担

分類全体の意味は、主論文の「分類を構成する四つの問題」と、[概念的な研究ノート](research/notes/CLASSIFICATION_ROUTE.md)から読めます。後者は旧分類キューを再開する文書ではなく、双対性・twist簡約・正則性・同型を結び付ける現行の見取り図です。

関連研究からの入力として、[as-decidabilityの概念的認識ノート](research/notes/as-decidability-conceptual-recognition.md)を置きました（2026-12-12）。可換四直線cycleへの全通常graded持上げと、一般の可換(2,2)完全交叉で指定中心と交わる双対切断について、四次までのFrobenius対合から正則正規列を回復します。相対Noetherian性からのKoszul開性も参照し、全通常graded型に対する分類非依存の証明に残る仮定を区別します。既存の全分類・可構成性・公表工程を保持し、終端族との全係数同定は未実施です。

- **双対性。** 線型14641解消、Frobenius双対、四次トップと中山自己同型は、正則対象の同じ構造を異なる方向から表します。
- **簡約。** 内在的な標準単冪分解 `(B,G)` と、全係数被覆のために選ぶ終端表示 `(C,H)` は役割が異なります。
- **正則性。** 有限スペクトルに属する候補の全許容係数・退化点で、全次数の正則性を証明する部分が詳論の中心です。
- **同型。** 最終関係六平面の全基底変換で比較します。七スペクトル型、CYの七交換子層、可換点の六変形成分は異なる区分です。交換子数もtwistでは変わります。

| 記号 | 原稿 | 役割 |
|---|---|---|
| 主論文 | [papers/as4.tex](papers/as4.tex) | 短い主定理、有限係数被覆、全同型、可構成性、代表族、先行研究との比較 |
| S | [as4-spectra.tex](papers/as4-spectra.tex) | 中山スペクトルの有限下降、単冪解除、同型と共通の正則性判定 |
| C | [as4-calabi-yau.tex](papers/as4-calabi-yau.tex) | Calabi–Yau層 $\nu=I$ の全係数分類 |
| N | [as4-scalar-minus.tex](papers/as4-scalar-minus.tex) | 負恒等中山層 $\nu=-I$ の全係数分類 |
| Q | [as4-scalar-quarter.tex](papers/as4-scalar-quarter.tex) | 原始四乗根中山層 $\nu=\pm iI$ の全係数分類 |
| F | [finite_cubic_pfaffian_ja.tex](papers/finite_cubic_pfaffian_ja.tex) | 第一形式の必要式、有限三次被覆、Pfaffian降下、重根と全閉係数 |
| モジュライ稿 | [as4-moduli.tex](papers/as4-moduli.tex) | 全277成分の一般族・一般全自己同型群・関係空間次元・有理商と商スタックの次元 |
| 独立稿 | [nonkoszul_frobenius_ja.tex](papers/nonkoszul_frobenius_ja.tex) | 二次Frobenius代数の非Koszul例と、低次数の検査の限界 |

主論文と五詳論は相互参照を持ち、詳論の定理番号には S、C、N、Q、F の接頭字を付けます。[論文の読み方と組版](papers/README.md)から必要な詳論を選べます。全証明ソースは [research/proofs/](research/proofs/) に保持し、[論文分担](papers/series.json)と各原稿から辿れます。

研究ノートは [research/notes_ja.tex](research/notes_ja.tex)です。スペクトル、負恒等、四乗根、第一形式の有限被覆・対角層・境界を主題別に整理し、局所化条件・例外・反例・方法の障害と現行証明への参照を保持します。詳細な構造簡約の入口は [CLASSIFICATION_ROUTE.md](research/notes/CLASSIFICATION_ROUTE.md)、計算手順は [COMPUTATION_GUIDE.md](research/notes/COMPUTATION_GUIDE.md) です。[CLAIMS.json](research/CLAIMS.json)と[COVERAGE.md](research/COVERAGE.md)は必要な主張だけを検索します。独立した[Z-algebra周期性の研究](research/z_periodicity/README.md)も保持します。

## 先行研究との関係

主論文のIntroductionは、既知の解消・ポテンシャル理論、Sklyanin・Clifford・各種拡大、三次元と四次元の部分分類、変形量子化、近年のモジュライ・不変量計算と具体的に比較します。RRZの有限位数化という既知の存在結果と、本稿の一様な射影位数、明示的な終端表、全許容係数、同型記述を区別します。一次資料の仮定・参照箇所・URLと未確認点は [CURRENT_COMPARISONS.md](research/literature/CURRENT_COMPARISONS.md) に集約します。

## 構造的な簡素化と継続する副課題

二対合Koszul判定は、指定Hilbert級数・相補平面等の仮定の下で六つの全次数コロン等式と二つの完全対合から導き、判定自体のFrobenius・中山仮定を除きました。Qの全域巡回核は二正規化チャート上の自由直和因子として係数拡大と可換であり、正則な種点は候補全分類を使わず六関係と11イデアル濾過から直接証明します。[二対合判定](research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex)・[巡回核](research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex)・[独立種点](research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_BINARY_ZERO_COMPLETE.tex)

三対一の三次トップ第一族は全 $h\in\{1,-1,i,-i\}$・全 $v$、第二族は全 $n\ne0$・両種類の $H$（スカラー型の両平方根を含む）、三重負・単純正の四次終端は五行全てについて、同じ左右階数二の融合積からAS正則性を導けます。二つの三次元因子を独立に構成し、共通底への埋込みと左右の自由基底を証明しています。[三対一の共通構成](papers/sections/spectra-opening.tex)

通常の二超平面融合積には、二次双対の独立な相互零積対が存在することが必要十分です。固定した超平面 $L,M$ の実部分代数について、追加の二次接合元の最小個数は $g=\dim R-\dim(R\cap L^{\otimes2})-\dim(R\cap M^{\otimes2})+\dim(R\cap(L\cap M)^{\otimes2})$ です。[一般認識と接合次元](papers/sections/as4-consequences.tex)

非共有二平方の有限正則チャートでは、$p=0$ に通常の二超平面融合積はなく、$p\ne0$ には超平面の非順序対が正確に二組あります。しかし各因子の二次元数は8、追加二次接合元は4個であり、融合積を与える任意の共通底に対して、両因子の左右四つの $\operatorname{Tor}_1$ の内部次数2部分は全て二次元です。したがって有限正則チャートの全域で、三生成元AS正則因子と左右自由性を使う構成では正則性を証明できません。$t=\pm1$ も含む結論で、無限遠チャートは今回の判定に含めません。全有限正則域を扱う既存の十三イデアルの証明を保持します。[全相互零積対と非平坦性](papers/sections/as4-consequences.tex)

1. 非共有二平方の[有限チャート](research/proofs/CY_ONE_COMMUTATOR_TWO_SQUARES_FINITE_REGULAR.tex)で、双対の右零化イデアルの四周期から、十三イデアルの全次数コロン等式を概念的に導く。Frobenius対合と生成空間の関係を使い、$t=\pm1$ と二つの除外曲線を保持する。
2. 第一形式の境界同定など、指定された局所入力の含意を点検し、全閉係数の証明を維持して詳論を読みやすくする。全927検証の一律再実行を再開条件にしない。

詳論のPDFしおりでは、上付き・下付きの明示表記を整える編集課題も残ります。具体的な着手先は [HANDOFF](research/HANDOFF.md)、[簡素化指示](prompts/SIMPLIFICATION.md)、`STATE.maintenance.simplification` に置きます。新しい説明が既存証明の全適用範囲を覆うまで、従来の正則性証明を置き換えません。

## 検証の状態

指定範囲の完全分類は原稿上の到達点です。登録検証は **927件**を保持し、今回の局所的な論理点検・計算・文献確認と、全件再実行を区別します。実行した対象・結果・資源制約は [research/VALIDATION.md](research/VALIDATION.md) が正本です。人間の共同研究者による数学的確認、形式証明、外部査読の実施記録はなく、原稿は未投稿です。

分類本体第477版の命題と独立モジュライ稿第31版には証明を記載し、局所的なAI論理点検と有限の記号係数検算を区別して記録します。組版・PDF表示の完了範囲は [VALIDATION.md](research/VALIDATION.md) の現行記録によります。現行モジュライ稿・方針の組版と新しい検算の成否は同記録を参照してください。六稿連動組版と全927検証の実施状況も同記録に従い、旧版の全文組版成功を変更後の全文検証とは扱いません。[論文の読み方と組版](papers/README.md)・[環境の補足](research/audits/LOCAL_TEX_SETUP.md)

## 組版と必要な検証

repoルートで実行します。主論文と五詳論のいずれかを選ぶと、相互参照のため六稿を連動して組版します。`--only as4` でも主論文だけの単独組版にはなりません。

```sh
# 主論文と五詳論を連動組版する。
python3 code/build_pdfs.py --only as4
# 同じ指定をmakeから実行する。
make pdf PYTHON=python3 DOCUMENT=papers/as4

# 研究方針だけを組版する。
python3 code/build_pdfs.py --only research/plan_ja

# モジュライ稿だけを独立に組版する。
python3 code/build_pdfs.py --only as4-moduli

# 主論文・五詳論・独立二稿・方針・ノートの全十文書。
python3 code/build_pdfs.py

# 課題構造と必要ファイルを検査する。
make check PYTHON=python3
# 関係する検証コマンドを表示する。実行はしない。
python3 scripts/research_context.py --commands --match direct349
```

LuaLaTeX・latexmkとVS CodeのLaTeX Workshopを使い、root相対の `input` と `build/` のPDF・SyncTeXを揃えます。六稿の相互参照を新規環境で作る際は上の連動ビルドを使います。設定は `.latexmkrc` と `.vscode/` です。大きな詳論を保存するたびに全組版せず、必要なときにビルドを明示して実行します。

全件検証は `make verify`、既存の予算付き管理ドライバは `make research` です。登録した `validation_commands` を削って合格にせず、必要な依存の確認範囲を記録します。固定入力を上書きする検証器は独立した作業コピーで実行します。

## Cloud環境と固定計算資産

環境には **`uedakazushi/as4` と非公開の `uedakazushi/as4-data`** を追加します。原稿・全証明・検証コード・小入力・分割manifest・固定台帳は `as4`、大容量入力は `as4-data` の固定Release添付に置きます。データrepoのGitは目録と管理用ソースを保持します。

```sh
bash scripts/cloud_codex_setup.sh
.venv/bin/python scripts/cloud_research_start.py
```

セットアップは依存導入と小さい起動検査を行います。全検証・全資産取得・別のCodexプロセスを起動するものではありません。通常と異なる配置では `AS4_REPO_ROOT` と `AS4_DATA_ROOT` に各チェックアウトの絶対パスを指定します。初期 `core` と `tangent-open` は外部資産0件です。[開始指示](START_CODEX_ja.txt)・[Cloud環境の実確認](CLOUD_SETUP_STATUS_ja.md)

Gitのclone接続とRelease APIの認証は別に確認します。非公開Releaseを取得するには、その保存先への認証済み読取アクセスが必要です。利用者・環境の正規の認証を使い、資格情報をrepoやログに書きません。大川さんは招待済みですが、本人による取得は未確認です。

```sh
git clone git@github.com:uedakazushi/as4.git as4
cd as4
make setup
make context
make check
python3 scripts/assets.py plan --profile first-i-pf495
python3 scripts/assets.py fetch --profile first-i-pf495
```

[assets/lock.json](assets/lock.json)から必要分だけを選び、SHA-256を照合して元の相対パスへ復元します。取得不能なら、その証拠に依存する確認を完了扱いにしません。[選択取得手順](assets/README.md)・[移管の検査記録](assets/migration/README.md)

履歴切替前の作業コピーを使っている場合は、新しいディレクトリへcloneし直し、必要な未反映編集だけを移します。旧mainや旧作業ブランチのmerge、全ブランチ・全タグの再push、証拠中の古い出典SHAの置換は行いません。他研究の固定参照は[復元手順](assets/migration/README.md#固定参照の復元)から辿れます。

## 保存と共有

通常commit/pushは承諾を求めず、一担当が節目と15〜30分を目安に行い、他の作業者の変更を保持します。通常運用でforce push・履歴改変・GitHub Actionsの追加や起動は行いません。PDFは原則Git追跡せず、定常的なLibrary二重保存やZIP作成も不要です。push不能時の緊急保存は、共有が認められた非公開の保存先を使います。

本repoの原稿・ノート・方針・READMEを保存してから、最新の[共同研究hub](https://github.com/uedakazushi/research-hub-okawa)を読み、主要到達点・確実性・次の課題・依存・再開先・実確認日を通常commitで反映します。repo保存とhub更新の成否は別に確認します。著者、公表・投稿、外部送信、共有範囲・権限変更を通常の整理や保存から推定しません。

