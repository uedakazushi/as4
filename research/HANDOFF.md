# AS4 の現行再開先

2026-12-09 / 運用版31。現行研究は第509版（分類本体第477版・モジュライ稿第31版）、未投稿です。最初に[研究方針](plan_ja.tex)と[AGENTS.md](../AGENTS.md)を読み、`STATE.json` の `publication.release_plan` を確認します。公表工程を優先し、完了した分類とモジュライの数学キューは維持します。

概念的な再開先は、主論文序論の「分類を構成する四つの問題」と[現行の概念ノート](notes/CLASSIFICATION_ROUTE.md)です。双対性の有限データ、実自己同型群内のtwist簡約、全許容係数での正則性、最終六関係による同型という順に読みます。標準単冪分解と終端表示は別の役割を担います。通常融合積の存在、三次元AS正則因子による十分性、共通底上の左右平坦性を分け、三対一終端での共通証明と非共有二平方有限チャートでの全域障害を確定しています。二対合判定・独立種・巡回核の有効な簡素化も保持し、既存の分類キューと全分類の結論は維持します。

## 次に行う公表作業

最初は **REL-001：公表主張と必要依存の確定**です。[研究方針](plan_ja.tex)の公表計画を正本とし、[実行指示](../prompts/PUBLICATION.md)に従います。

1. `C-GLOBAL`の推移依存748件（内部点検484、pending264）を現行本文・検証記録と照合し、記録不足、実質的な未点検、代替証明で不要な旧依存を分けます。pendingを誤り・証明欠落と同義にしません。
2. 分類では第一形式の全閉係数とQ/Fの指定交換子層の境界同定を、モジュライでは局所成分判定と最後の二親平面包含を代表的な点検先に選びます。全証明の一括読込を前提にしません。
3. 公表する主張から必要証明・入力までの経路を確定して、REL-002（分類）、REL-003（277成分）、REL-004（文献比較）へ分担します。REL-004ではIngalls v1と近年の関連一次文献を照合済みです。残る族別比較は、同一中山型の代表を選び、係数域と一般全群を合わせて最終六平面を比較することから始めます。Bhatoyの明示三族は反復Ore表示へ同定しましたが、23代表全体の全係数対応は残ります。

既存PUB工程の完了は内部候補の準備記録です。新工程の終了条件を満たしたか、人間の確認が済んだか、外部公表したかを別に記録します。第一週の目標は点検範囲の確定であり、公表日の確約ではありません。主定理の範囲を広げる新規研究、全交叉の分類、全体形式化を必須作業に加えません。

## 全既約成分の決定

標数零の代数閉体上の標準14641型四次元二次AS正則代数について、通常の次数付き同型で飽和した関係六平面の被約閉包を扱う。 **全既約成分数は277**。次元24から15まで降順に **2、2、1、2、1、7、18、27、69、148** 成分である。 [全体定理](proofs/MODULI_COMPLETE.tex)・[検証範囲](VALIDATION.md)

原始四乗根の二被約点では U₂₁ 主曲線が U₁₁₁ 主部の閉包に入り、後者は第一形式の18次元成分の因子である。全対象の成分数・一般族・一般全群・二つの商次元の決定は完了した。次の研究上の点検は、横断親の五変数表示と衝突の有理曲線を共通補題として読み直し、独立稿の局所証明を簡素化すること。先行文献との照合・成分の交叉・外部査読は別の課題として残る。

## 分類本体の到達点

対象は標数零の代数閉体上、連結局所有限・次数一生成、大域次元四、Hilbert級数 $(1-t)^{-4}$ のAS正則代数です。有限階数の自由解消、二次性・Koszul性は既知の定理から従います。

主定理は、**任意の対象が、中山の四乗がスカラーとなる対象の、一回の次数付き自己同型twistと次数付き同型になる**という一文です。その条件から中山の半単純性と十六乗が恒等であることが従います。精密な分類は七つのスペクトル型・38参照を使い、$\mathcal T$ を「表に対応する六関係の全許容係数族」と定義します。参照数を同型類数や既約成分数とは解釈しません。

全許容係数での正則性、全対象の被覆、最終関係六平面による全次数付き同型が原稿にあります。関係平面の対象集合はGrassmann多様体の可構成集合です。標準単冪分解と中央化群の式は任意の終端表示とは区別します。[主論文](../papers/as4.tex)・[精密な分類定理](proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)・[可構成性](../papers/sections/as4-consequences.tex)

分類キューは完了のままです。`project_status=complete`、`next_task_id=null` や、contextの `GLOBAL-001` を新たな未解決分類の指示と読まず、全既約成分・次元の研究を `STATE.moduli` で進め、証明の簡素化と公表準備も保持します。具体的な誤りが見つかれば、依存する主張を訂正して必要な数学課題を再開します。

## 論文の入口と依存

主原稿は [papers/as4.tex](../papers/as4.tex) です。基本設定・短い主定理・有限係数被覆・全同型・可構成性・代表族と、詳しい先行研究比較を収めます。技術的細部は次の五詳論へ分担しています。

| 接頭字 | 詳論 | 主な入力・出力 |
|---|---|---|
| S | [as4-spectra.tex](../papers/as4-spectra.tex) | 有限位数下降、単冪解除、同型、共通の正則性判定 |
| C | [as4-calabi-yau.tex](../papers/as4-calabi-yau.tex) | $\nu=I$ の全係数分類 |
| N | [as4-scalar-minus.tex](../papers/as4-scalar-minus.tex) | $\nu=-I$ の全係数分類 |
| Q | [as4-scalar-quarter.tex](../papers/as4-scalar-quarter.tex) | $\nu=\pm iI$ の基点幾何と全係数分類 |
| F | [finite_cubic_pfaffian_ja.tex](../papers/finite_cubic_pfaffian_ja.tex) | 第一形式の必要式、有限三次被覆、Pfaffian降下、重根と全閉係数 |

Qは第一形式についてFの結論を使います。逆にFはQの全域巡回核、独立な正則種、指定した交換子層の分類を使います。主論文の完全被覆を、入力となる各終端の正則性へ逆用しません。全証明ソースを `proofs/` に保持し、[論文の読み方](../papers/README.md)・[series.json](../papers/series.json)と各詳論から辿れます。[二次Frobenius非Koszul例](../papers/nonkoszul_frobenius_ja.tex)は独立稿として保持し、通常の分類キューへ戻しません。

Qの [EX335の正則性](proofs/SCALAR_QUARTER_B2S_EX335_POSITIVE_KOSZUL.tex) がFの [二完全束補題](proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex) を使う経路は、零化イデアル・四平面のcolon・二つの完全対合を明示して点検しました。元の六関係代数のAS正則性を先に仮定する循環はこの経路にありません。二つの元係数検算も再実行して合格しています。この局所的確認を六稿全体の独立監査とは扱いません。

表示を取り出す入口は[CLASSIFICATION.md](CLASSIFICATION.md)と[CLASSIFICATION_ATLAS.csv](CLASSIFICATION_ATLAS.csv)、有効な研究知識は[notes_ja.tex](notes_ja.tex)と[CLASSIFICATION_ROUTE.md](notes/CLASSIFICATION_ROUTE.md)です。研究の到達履歴をこの入口へ再蓄積せず、具体的な証明・例・障害はそれらの現在の記述を読みます。Q/Vの比較とZ-algebra周期性などの独立成果も保持します。

## 独立な入力と方法の適用範囲

[全域巡回核](proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex) の命題 `prop:quarter-balanced-split-cyclic-kernel` は、二正規化チャートの有理多項式環に $i$ を加えた環上で、階数12の自由直和因子と任意の係数拡大との可換性を証明します。第一形式には $t\ne0$ と $t=0$ を分けて使い、この二つから三変数環上の大域基底を結論しません。

[独立種点](proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_BINARY_ZERO_COMPLETE.tex) の `lem:quarter-balanced-independent-seed` は、明示六関係から二次双対の全消滅・Frobenius性・11イデアルの全次数コロンを構成します。候補全分類とFの正則性は入力にしません。二次補助環が分裂しても各体因子で判定し忠実平坦降下します。再現コードは `python3 code/verify_scalar_quarter_independent_seed.py` で、SymPy・python-flint以外に外部資産を要しません。

Fの `lem:two-perfect-pencils-Koszul` は、次数一生成・指定Hilbert級数・相補平面という基本仮定の下で、六つの全次数コロンと二つの完全対合からKoszul性を導く形にしました。Frobenius性や中山条件はこの補題の仮定ではなく、AS正則性への復元や具体例でコロンを確かめる段階に分離します。

## 融合積の構造と確定した適用範囲

[Sの共通構成](../papers/sections/spectra-opening.tex)は、三対一の三次トップ第一族の全 $h\in\{1,-1,i,-i\}$・全 $v$、第二族の全 $n\ne0$・両種類の $H$（スカラー型の両平方根を含む）、三重負・単純正の四次終端の五行を覆います。三つの命題 `prop:as4-quarter-cubic-amalgam`、`prop:as4-quarter-cubic-second-amalgam`、`prop:as4-negative-quartic-amalgam` には、元六関係、共通底、独立に正則性を示す三元因子、埋込み、左右階数二の自由基底があります。既存のAS4正則性を因子の証明へ逆用せず、AS4正則性の共通の別証明を与えます。

[主論文の一般認識](../papers/sections/as4-consequences.tex) `prop:as4-two-hyperplane-pushout-converse` により、二次代数の通常の二超平面融合積は、二次双対の独立な相互零積対と同値です。$S=L\cap M$ とし、$r_L=\dim(R\cap L^{\otimes2})$ 等と置けば、追加二次接合元の最小個数は $g=\dim R-r_L-r_M+r_S$ です。因子のAS正則性・平坦性はこの認識からは従いません。

[有限チャートの全対分類](../papers/sections/as4-consequences.tex) `prop:as4-two-squares-mutual-zero-classification` は、正則域 $tF_-F_+\ne0$ において $p=0$ なら通常融合積が存在せず、$p\ne0$ なら二つの非順序超平面対があることを示します。その選択は

\[
pt(s^2+1)+\bigl[p(t^2+1)+2\bigr]s=0
\]

で与えられ、判別式は $F_-F_+$ です。全正則点で $r_L=r_M=1,r_S=0,g=4$、実因子の二次部分は $C_2=D_2$ で八次元になります。融合積を与える任意の共通底 $B$ について $B_2=C_2=D_2$ が強制され、$\operatorname{Tor}_1^B(k,C)_2$、$\operatorname{Tor}_1^B(C,k)_2$ と $D$ 側の二つも全て二次元です（`cor:as4-two-squares-amalgam-nonflat`）。従って全有限正則域を、AS3因子と左右自由性のある融合積で証明する方針は採りません。$t=\pm1$ も含む結果であり、無限遠チャートへの延長は主張しません。

## 継続する構造的な副課題

1. **十三イデアルのコロンを構造から導く。** [有限チャートの既存証明](proofs/CY_ONE_COMMUTATOR_TWO_SQUARES_FINITE_REGULAR.tex)の双対 $E$ で、右零化イデアルの四周期 $\operatorname{ann}_r(\alpha)=uE$、$\operatorname{ann}_r(u)=\chi E$、$\operatorname{ann}_r(\chi)=wE$、$\operatorname{ann}_r(w)=\alpha E$ を出発点にします。同証明の記号を用い、Frobenius対合と生成平面・超平面の関係から、残る全次数コロン等式を導く共通補題を探します。既定の $t\ne0$ と $F_-F_+\ne0$ のほかに逆元条件を加えず、$t=\pm1$ も保持します。低次数一致だけでKoszul性と結論せず、従来の十三イデアル・十二コロンの証明は保持します。
2. **他の局所依存を点検する。** Fが使う指定交換子層への境界同定など、具体的な含意を選びます。完了したPUB-001や全927検証を一律に再起動せず、必要な証明と全閉係数の適用範囲を保ちます。

左右階数二の融合積の定理は、共有平方二族・外積階数二・負中山の冪零二族にも適用済みです。共有平方の従属境界では大域次元は無限になります。個々の共通証明の適用範囲を明示し、全終端が融合積から得られるとはしません。[簡素化指示](../prompts/SIMPLIFICATION.md)・[共通表示](proofs/TERMINAL_FAMILY_PRESENTATIONS.tex)

## 既知結果と本研究の位置

主論文Introductionと[一次資料比較](literature/CURRENT_COMPARISONS.md)を対で読むことができます。自動有限性と14641解消、ポテンシャル表示、Mori–Smithのtwist公式は既知です。RRZとIngallsの有限位数化の存在と、本稿の一様な射影位数・終端表・全許容係数・同型記述を区別します。Ingallsは相異なる中山固有値の整域を含む部分分類で、必要条件スキームは本稿と同じですが除外層があり、91族と277成分の差は新成分数ではありません。一般Hopf cocycleでは本稿の全対象が一類になりますが、一自己同型のZhang twistや通常同型とは異なります。書誌・参照箇所・仮定・未取得本文の限界は比較資料に集約します。

Ingalls v1の $F_{71},F_{72}$ の未確認正則性は、[主稿の明示同型](proofs/INGALLS_F71_F72.tex)と[Sの九コロン](proofs/SEMISIMPLE_EIGHTH_ROOT_ISOLATED_FILTRATIONS.tex)で確定しました。全分類や277成分を使わず、原文十二関係からの独立な厳密計算も通過しています。再現は `python3 code/verify_ingalls_f71_f72.py`。Noether整域性・閉包全点・残る網羅性予想は未解決のままです。Q/V一般値の分離は先行研究に帰属させ、本稿の全非零係数での強化を明記しました。三周期OreのFourier変換では三乗根の枝を保ち、`python3 code/verify_ore_literature_branch.py`で確認します。

## 検証の範囲と未実施事項

[VALIDATION.md](VALIDATION.md)が実行結果の正本です。登録927コマンドを保持し、今回の局所的な論理点検・計算・文献確認と全件再実行を区別します。C2/F38の旧巨大表の全再生成は今回の確認に含まれません。固定ハッシュの照合、元係数からの再計算、正則四次枠による代替経路の確認も同記録で区別します。旧資源制約のある計算は、その証拠に現在も依存するかを確認して扱います。

人間の共同研究者による数学的確認、外部査読、形式証明は未実施です。原稿は `unsubmitted_draft` であり、公表段階は `STATE.publication` を参照します。著者・貢献分担、謝辞・AI利用の記載、公表先・投稿先、配布する証拠と取得手段は共同研究者が判断する事項です。

分類本体第477版とモジュライ稿第31版の証明の記載、局所的なAI論理点検、有限の記号係数検算、組版・PDF表示は、[VALIDATION.md](VALIDATION.md) の現行記録で区別します。モジュライ稿・方針の現行組版、六稿連動組版と全ノート組版の実施状況も同記録に従います。旧版の全文組版成功を現行全文の検証とは扱いません。詳論のしおりに残る上付き・下付きの平坦化は、本文と別の明示表記で整える編集対象です。環境の制約は [LOCAL_TEX_SETUP.md](audits/LOCAL_TEX_SETUP.md) を参照します。

## 組版・入力取得・保存

repoルートから実行します。

```sh
# 必要な入口と登録検証を表示する。検証自体は実行しない。
python3 scripts/research_context.py
python3 scripts/research_context.py --commands --match direct349

# 主論文を選んでも、相互参照を持つ六稿を連動組版する。
python3 code/build_pdfs.py --only as4

# モジュライ稿だけ。
python3 code/build_pdfs.py --only as4-moduli

# 方針・ノート・独立二稿を含む全十文書。
python3 code/build_pdfs.py

# 必要になった固定資産だけを計画し、取得する。
python3 scripts/assets.py plan --profile first-i-pf495
python3 scripts/assets.py fetch --profile first-i-pf495
```

LuaLaTeX・latexmk・LaTeX Workshopの設定を使い、root相対のinputと `build/` のPDF・SyncTeXを揃えます。全資産の取得や全証明書の一括読込を再開条件にしません。Cloudでは本体と非公開 `as4-data` を環境へ追加し、[READMEの手順](../README.md#cloud環境と固定計算資産)で起動します。Gitのclone権限とRelease APIの認証は別に確認し、[固定lock](../assets/lock.json)に従って元パスへ復元し、SHA-256を照合します。共同研究者本人の取得は未確認です。

通常commit/pushは承諾を求めず、一担当が他の変更を保持して行います。原稿・ノート・方針・READMEを先に `as4/main` へ保存してから、最新の[共有research-hub-okawa](https://github.com/uedakazushi/research-hub-okawa)の該当項目を更新し、成否を別々に確認します。通常のforce push・履歴改変・GitHub Actionsの追加や起動は行わず、定常的なLibrary二重保存・ZIPは不要です。PDFは原則Git追跡しません。認証・共有範囲・著者・公表・投稿の許可を通常保存から推定しません。

