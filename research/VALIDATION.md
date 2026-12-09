# 検証の状態

## MathSciNet・zbMATH Open による先行研究比較（2026-12-09・文献比較第4版）

基準 commit は `013efc939891249a3c20ad6c3025d1b90761b726`。公開 MR Lookup と zbMATH Open API の文献照会に基づく書誌、原典の箇所、取得範囲を[文献比較表](literature/CURRENT_COMPARISONS.md)に記した。CGS 定理1.1は2006年および2014年に保存された著者公開版の6関係を読み、Pym §3.2の (5) と照合した。出版社組版のCGS定理本文と MathSciNet の契約版 review 本文は未確認である。

- Pym の表示と CGS の著者版定理1.1が指定した開集合上で通常の次数付き同型にならないことは、関係空間の交代部分と、その定める平面を零とした二次商による本文の証明で示した。別の読み手による二次関係の再計算でも同じ開条件と核の次元式を得た。全ての特殊パラメータや任意の twist の下での比較には用いない。
- [比較用の計算](../code/verify_database_family_comparisons.py)は `python3 code/verify_database_family_comparisons.py` で再現できる（Python 3, SymPy）。符号6個の64通り、添字の全24置換、負の三角形の個数を比較し、通常の同型類の個数を 3,5,3 と得た。また有理関数体上で、Pym の6関係の対角変換後の16係数、固定ピボット小行列、特殊化後の6個の量子係数を確認した。一般パラメータの非同型と特殊化の存在は本文中の証明による。
- `make check PYTHON=python3`、`python3 code/verify_paper_series.py`、`python3 code/verify_moduli_component_census.py` が通過した。主稿・五詳論の直接証明入力1564件、再帰証明源1571件に変更はない。277成分については既存台帳と記載の対応を検査した。
- 分類六稿とモジュライ稿で引用・相互参照が収束し、配布版は主稿34頁、モジュライ稿327頁となった。全361頁の文字・物理的ページ境界と、正規名の各稿を含めた320件のファイル間リンクの宛先を検査した。両表紙・目次、符号型、Pym と CGS、二次曲面商、楕円特殊点および Clifford 型の改訂箇所を画像で確認した。方針稿は2巡で8頁に組版した。登録検証の全927件の再実行、全分類の独立監査、人間の査読は今回の検査に含めていない。

## 楕円族、Clifford 型、Sridharan 包絡代数、二次曲面商（2026-12-09・文献比較第3版）

基準は `995bbd997eb72f24023630b08d33a47bb5310d91`。モジュライ稿の系8.3は複素楕円族の4等分点を2つの通常軌道として量子・Sklyanin 両成分に入れる。命題5.1と11.4は量子多項式族の係数トーラス全域で、それぞれ指定した整二次曲面商と通常 Clifford 代数の自己同型 twist を判定する。主稿 §5.2 は次数1の正則中心元を持ち商が可換3変数多項式環となる場合に、定義関係・中山自己同型と既知の2正規形を照合する。比較の対象と原典は[追加調査](literature/CURRENT_COMPARISONS.md)に記した。

- `python3 code/verify_sridharan_literature.py` は2つの3次式と生成元の取り替えから各6本の関係を計算し、He–Van Oystaeyen–Zhang の Theorem 5.5 第1行、第5行の斉次化に一致することを確認した。係数は $\mathbb Q(i)$、計算は可換多項式環の記号微分と係数比較。2つの生成元変換の行列式は順に $-1/2$, $1$。完全性や全次数の正則性の根拠は、本文の逆構成と適用した PBW・斉次化の定理である。
- `make check PYTHON=python3`、`python3 code/verify_paper_series.py`、`python3 code/verify_moduli_component_census.py`、`python3 code/verify_cy_alpha_zero_leading.py`、`python3 code/verify_ingalls_component_charts.py` を再実行した。6稿間の証明入力・参照、既存の成分台帳、比較の基準となる2正規形と前版の6族について通過した。登録された全検証の再実行や分類全体の外部査読は行っていない。
- 量子族の2判定と楕円族の閉包への包含は本文中の証明による。既知の正規形と今回の帰結を区別し、共通の2軌道から成分の全交叉を推定しない。直前の固定版まで未取得だった Zhang 1996 の掲載版、階数3・4の二次曲面についての著者公開本文を確認した。

- 分類六稿・モジュライ稿および配布用の2稿で引用・相互参照が収束した。配布用の主稿33頁とモジュライ稿327頁は、全頁で本文の存在と文字のページ境界を検査した。表紙、目次、主稿の正規形の比較、モジュライ稿の命題5.1・系8.3・命題11.4と長い式の改行を画像で確認した。正規名・配布版間で検査したファイル間リンク320件の名前付き宛先は全て解決した。研究方針は2回の組版で8頁に安定した。

## Ingalls の六成分の同定と文献比較（2026-12-09・文献比較第2版）

基準 commit は `7b7a31c38a35e1e6f262d4356aa9aca5bf7049a7`。主稿に先行するスペクトル制限、個別の同型・twist の判定、二項代数と点スキームによる判定範囲を記載した。モジュライ稿の命題 `prop:ingalls-component-comparison` は Ingalls v1 の $F_1,F_2,F_3,F_4,F_5,F_{10}$ の六つの通常飽和閉包を同定する。既存の分類・277成分を再証明する作業ではない。

- `python3 code/verify_ingalls_component_charts.py` が通過。Appendix B の六組36関係を16個の順序付き二文字に展開した。独立な可逆変数上、各方向の $6\times16$ 行列、六次小行列式、生成元の変換、関係の行変換を確認。平方根を要する3組は明示した被覆上で検算し、$F_{10}$ の正規化を含む13件が成立した。
- `python3 code/verify_ingalls_f71_f72.py` を再実行し、両正規形の関係変換、双対の次元、完全対合、九コロンが通過。射影自己同型群 $\mu_4$ と通常 twist に対する射影中山の不変性は、主稿で原関係の係数から直接証明した。
- `make check PYTHON=python3`、`python3 code/verify_paper_series.py`、`python3 code/verify_moduli_component_census.py` が通過。六稿の証明入力数は維持し、意図した射影自己同型の追記に合わせて証明源 digest を更新した。成分照合は台帳・表示の整合性検査で、全成分の数学的な独立証明や全927件の再実行を表さない。
- 分類六稿とモジュライ稿を LuaLaTeX で組版し、未解決の引用・相互参照は0件。配布版の主稿は30頁、モジュライ稿は326頁。両表紙・目次、比較の主稿本文4–5頁と20–21頁（PDF 6–7頁と22–23頁）、モジュライ稿の命題4.3（本文70–71頁、PDF 72–73頁）を画像で確認した。配布版と正規名の参照先にまたがるファイル間リンク316件の名前付き宛先を検査した。方針稿も2回の組版で8頁に安定した。
- 調査原典と未確認の範囲は [一次資料比較](literature/CURRENT_COMPARISONS.md) に記した。

## 文献比較と二正規形の確認範囲（2026-12-09・研究第509版）

対象は分類本体477・モジュライ31を保持した研究509。基準mainは `7cf5f36c05de0ce60fbc73db566e9016f26d8abc`。主稿の先行研究比較とIngalls F71/F72の局所命題、モジュライ稿の比較、現行方針・ノート・入口を更新した。分類・277成分の原稿上の完了、公表候補、人間の確認・外部査読は従来どおり別の状態とする。

### 一次資料と帰属

Ingalls arXiv:2612.06596v1のTheorems A, D、Conjecture B、Convention 2.2.2、Proposition 3.2.1、Theorem 13.1.1、§12、§14、Appendix Bを本文で照合した。付随releaseのMANIFEST・再現説明・quick verifierの範囲は読んだが、外部stage Bの全計算は再実行していない。Huang–Nguyen–Ure–Vashaw–Veerapen–Wangの2024年定理と五著者の2025/2026年拡張、Bhatoyのbinomial稿、Ait Mohamed–El-BazのOre下降、最近のGS・point/line scheme・中心計算も一次資料へ戻った。Goetz v3の入力Proposition 3.5と証明はv2と同じである。書誌・版・参照箇所・未取得文献は `research/literature/CURRENT_COMPARISONS.md` に集約し、全文調査や優先権確定と同一視しない。

### 局所証明と厳密計算

`research/proofs/INGALLS_F71_F72.tex` の原文十二関係、原始根、生成元の二変換、六関係の線型結合、行列式を独立に照合した。正則性の入力は `SEMISIMPLE_EIGHTH_ROOT_ISOLATED_FILTRATIONS.tex` の二表示の局所証明だけであり、全分類・成分総数を前提にしない。既存の九コロンから全次数Koszul性へ進む論理も確認した。

- `python3 code/verify_ingalls_f71_f72.py`：通過。Q[rho]/(rho^8+1)上で両側と結合した関係の階数が全て6、変換行列式は1と-rho^4。原文表示から双対の次元列1,4,6,4,1,0、完全対合、全九コロンを再構成する。E5=0と次数一生成により全高次の消滅も含む。
- `python3 code/verify_semisimple_eighth_root_isolated_filtrations.py`：独立担当が再実行して通過。既存A/B表示の局所AS入力を確認した。
- `python3 code/verify_ore_literature_branch.py`：通過。三周期Ore族のFourier変換の全27係数、作用の対角化、係数変換の可逆性を確認した。A2のp=1枝とA1の原始三乗根枝を同定し、A1のp=1スカラー枝と混同しない。

証明、AIによる独立点検、厳密な有限代数計算を区別する。二正規形のNoether整域性・全閉包の特殊点・Ingallsの残る網羅性予想はここでは結論しない。新しい主張 `C-INGALLS-F71-F72` はこの局所的な範囲で台帳へ登録した。

### ソースと組版

既存の全証明源を変更せず、新しい `INGALLS_F71_F72.tex` 一件を主稿へ加えた。シリーズの直接入力は1564、再帰証明源は1571で、従来から各一件増である。新規入力を含む全ソースdigestを再計算し `papers/series.json` へ反映した。`python3 code/verify_paper_series.py`は六稿・3470ラベル・65引用キー/66書誌キーについて通過し、未定義参照・引用はない。既存の全主張台帳を保持したこと、追加局所主張の依存、JSON整合、`git diff --check`を確認した。LuaLaTeX組版は進行中であり、完了後に実施結果を記録する。PDFはGit追跡しない。

全927登録検証、全分類・277成分の独立監査、外部文献の全族との全係数対応、全頁目視、人間の数学確認、形式証明、外部査読、投稿はこの作業の実施範囲に含まない。REL-004は主要比較を本文へ統合した状態で、未取得本文・個別対応・優先権の残余がある。REL-001の既存監査分布748件（内部点検484・pending264）は変更せず、pendingを誤り数とはしない。

## 第508版の検証範囲

原始四乗根の二基点型で、二重根をもつ主曲線が三単根の主部の閉包に入り、その閉包が第一形式成分に入ることを検証した。前者では256語すべての先頭係数が同じ非零倍率で二重根のトップに一致する。後者では有理点の積と接条件の階数 $(44,42)$ を $\mathbf Q(i)$ 上で求め、横断する二親平面の五自由座標の多項式グラフにより有理曲線を復元した。十五個の Pfaffian の五次までの消滅に続いて、十一個すべての復元座標で分子の誤差の付値が分母の付値を少なくとも五上回ることを確認した。逆基底変換の極は高々四次である。従って正確な有理曲線の関係六平面が指定した AS 点に特殊化する。反対符号には係数共役を適用する。

第507版に記載した十一検証に続いて、第508版で再実行した十検証は `code/verify_moduli_` に続く star_graph_boundaries, finite_projective_spectra, quarter_transverse_parents, stabilizer_weights, three_cycle_and_twenty, short_scalar_spectra, quarter_double_root_collision, quarter_intersecting_parents, jordan211_three_eigenvalues, cy_finite_remaining の各 `.py`。すべて通過した。一般群の計算、既存の全次数正則性、各層の全係数の包含にはモジュライ稿が引用する個別の証明を用いる。

`python3 code/verify_moduli_component_census.py --tsv` で、277成分それぞれの一般族・全次数付き自己同型群・関係空間次元・両商次元・証明ラベルを出力する。成分表は一般群の次元別にも組版表と一致した。独立の照合で277件の群次元、93の成分認定箇所、71ファイルへの221件の証明書参照を点検した。第507版からの台帳の変更は証明箇所の補足に限る。モジュライ稿の430ラベルに重複はなく、299種の内部参照先を確認した。`python3 code/verify_moduli_atlas.py --source-root .` は向き付き38行・91チャート・215検算点を処理し、固定原典47ファイルの Git blob と一致した。全抽出28行・部分抽出10行で、未転記の七枝群の原典と成分定理の対応は研究ノートから辿れる。

分類六稿を LuaLaTeX で二巡組版し外部参照が収束した。分類六稿の検証器は直接入力1563・再帰証明源1570の固定ハッシュを検算した。モジュライ稿、研究方針、研究ノートも組版し、引用・参照の収束を確認した。研究課題選択の六テストが通過した。既存分類の登録927検証の一括再実行、全頁の目視校正、外部文献の全係数との対応・初出性の調査、形式証明、人間による査読は今回の検証範囲に含まない。

## 第507版の検証範囲

負恒等有限群の全二十成分を混合階数・交換子数で照合し、新しい星型の Schur 表示、十点の接階数、反射 Ore 境界を検算した。原始四乗根では二重点の分裂、三・四基点の全表示、五変数の横断親表示、五つの釣り合い非退化形式、非一様三行、正交換子の全有限群行を既存の全次数正則性の定理と照合した。三単根主部・二重根主曲線の極大性はこの版の二つの残余である。

再実行した検証器（code/verify_moduli_ の後の名前）は one_commutator_graph, star_graph_boundaries, primitive_length_two, primitive_positive_commutators, quarter_first_component, quarter_transverse_parents, quarter_large_bases, quarter_two_point_rigid, quarter_nonuniform, quarter_balanced_boundaries, primitive_cyclic_contraction。全十一件が通過した。標数97の小行列式を用いる箇所では既知の標数零の AS 点または単根持上げ、積行列の一定階数と分母を確認した。既存264件を保持し277件の両成分表と各商次元、全参照を照合した。モジュライ稿と研究方針を LuaLaTeX で組版した。分類六稿と既存927検証の一括再実行、全頁の目視校正、全先行文献との新規性照合は範囲外である。

## 第506版の検証範囲

非半単純中山の全固有値重複度・全Jordan型に対し適用する既存定理を照合した。正符号の短い二鎖をOre積の合流と三段鎖への変形で被覆し、三固有値の新しい成分で Q(ω) 上の五階数 (44,43,14,5,17) を確認した。有限射影群・恒等中山の十四成分は、七基点型の六関係の衝突、交換子の全次元と残る交差表の被覆を点検した。原始四乗根の巡回三次縮約は特異三次の核と成分認定点での法97の非零小行列を再現した。成分認定には標数零で別途示したAS性、積階数44と単元ピボットを使った。負恒等では二元束、Klein円錐、母線族の衝突、中心乗法の標識、混合階数三の星型の接階数、冪零正規化作用を照合した。

再実行した検証器は code/verify_moduli_ に続く jordan22_symmetric_limits, jordan22_alternating_limit, single_jordan_two_planes, jordan211_three_eigenvalues, short_scalar_spectra, cy_colliding_points, cy_finite_remaining, primitive_cyclic_contraction, klein_limits, one_even_marked, even_secant_ruling, even_secant_one_zero_limit, even_tangent_double_factor, mixed_five_complete, two_commutator_star, minus_mixed_three_zero の各 .py。旧260成分の全項目、264件の二つの成分表と商次元、証明ラベル・参照を照合。LuaLaTeXでモジュライ稿と研究方針を組版し、参照・引用の収束を確認した。旧分類927検証の一括再実行、分類六稿の再組版、全頁目視校正と先行文献に対する新規性の全面再調査は行っていない。

## 第505版の検証範囲

反射付き微分Oreの全五階数 (44,42,13,10,18)、二つの原始四乗根の通常関係点での (44,44)、零交換子CYの四単純基点と二重被覆での接階数を検算した。最後の一部の特殊点では法97の非零小行列式と、AS正則性から既知の標数零での積階数44を用いた。他の成分認定点は有理数体または Q(i) 上である。四つの二次元剪断群について、共通像・共通核・対角・Jordan各鉛筆の係数核、Schur条件またはOre関係、階数、標識の復元を各証明の検証器で確認した。正符号階数一の二つの合流と重複度三対一の三段化も再計算した。

実行した検証器は code/verify_moduli_ に続く common_kernel_pencil, common_image_plane, diagonal_pencil, short_diagonal_nonscalar, short_rank_two_nonscalar, short_jordan_pencil, short_scalar_spectra, subregular_triple, jordan211_positive_outer, jordan211_curved_sklyanin, cy_zero_four_points, short_unipotent_spaces, short_hyperplane_sections の各 .py。旧253件の記載を保持し、260成分の両表の各商次元と台帳、原稿のラベルと参照を照合した。モジュライ稿と研究方針をLuaLaTeXで組版し、参照・引用の収束を確認した。分類本体927検証の一括実行、分類六稿の再組版、全頁目視校正、文献初出性の再監査は行っていない。

## 第504版の検証範囲

正符号 (3,1) の三つの変形で256語の低次係数の消滅・初項、第三行の係数支配、第一・第四行の有理接階数 (44,43) を検算した。短い単冪型では反巡回の外積代数作用の同時核を全重みで求め、CY の六階数条件の Schur イデアルを有理数上で求めた。他の三指標の全重みの核と、指標1の重み零部の平坦化階数16を独立に確認した。十一の可換平方零作用すべてで四指標の同時核次元を算出し、三つの全矩形と二超平面では文字数ごとの核と純平方への縮約も検算した。両超平面で体積を一に規格化した八変数の厳密 Gröbner 計算と六関係から三段導分への帰着を確認した。残る六候補の分解は未決定である。

実行した14検証器は code/verify_moduli_ に続く jordan31_cy_slice, jordan31_minus, jordan31_torus, jordan31_cy, jordan31_cy_limits, square_zero_heisenberg_cy, short_unipotent_spaces, regular_unipotent_top, stabilizer_weights, regular_unipotent_ore, scalar_sections, regular_unipotent_cy, torus_0112_complete, short_hyperplane_sections の各 .py。有限射影群・非スカラーの159と六トーラスの63を一般点の群で区別し、既認定253の全記録の維持と原稿・ノートの次元表の一致を確認した。LuaLaTeXでモジュライ稿275頁、研究方針9頁を組版し、引用と参照が収束した。直前の第503版で分類六稿は組版済み。全927登録検証一括・全頁目視・全公表例との初出性の照合は第504版では行っていない。

分類六稿の固定ハッシュは、既に保存された一文字 Ore・長さ三ブロック・混合階数五の三証明の簡素化に追随していなかった。第477版の三ファイルだけを計算上差し戻すと元の二ハッシュに一致することを確認し、現行内容から再生成した。verify_paper_series.py（直接1563・再帰1570証明源）、verify_global_classification_atlas.py、verify_triple31_ore.py、verify_scalar_minus_zero_rank_five_complement_u_only.py も PASS。全927件の一括実行とは別である。

## 第503版の検証範囲

二原始四乗固有平面の両純から片純への変形で巡回四次語の全係数の特殊化を検算し、法97の両原始根で接階数 (44,44) と (44,45) を確認した。符号二平面での三つの鉛筆境界、符号三重における全係数の平滑化、原始四乗三重の十二孤立軌道と二曲線の接階数を検算した。固定スカラーの四つの巡回固有空間は全256語から独立に生成し、次元70,66,60,60および二文字ずつの転置と反転の作用を各係数で照合した。三つの残存線形切断の既約分解は未決定。

0001は既分類の三元二十六行における全標識を原稿で照合した。T12–T15の14点は法97と代数体で接次元15を検算し、T16–T18の四認定点、T2の因子軸交換も再現した。六つの重み表の共有成分を二通りに集計し、トーラス成分63の内訳と一般群の台帳とを照合した。正符号単冪(3,1)の第二行でグラフ作用と全接空間を有理数上で計算し、法101の二変数切片の全残差で切断長3,5,7,9,9を確認した。この長さを標数零で同じと仮定せず、特殊ファイバーの零次元性から準有限性を持ち上げた。一致軸成分の認定点とW_aの同定も全256係数で再検算した。

実行した22検証器は code/verify_moduli_ に続く jordan31_cy_slice, jordan31_cy, quarter_triple_finite, quarter_flag_components, signed_four_odd, triple_signed_finite, signed_two_odd, torus_0001_cyclic_boundary, torus_0001_last_three, torus_0001_elliptic, signed_invertible_pencils, jordan31_minus, jordan31_torus, finite_projective_spectra, quarter_secants, ore_exceptional_four, quarter_tangent_points, nil22_retwists, torus_0001_twisted_rows, matching_axes_component, binary_derivation_smoothing, scalar_sections の各 .py（ore_exceptional_four は --exact）。旧201成分の全項目、253成分の両表と商次元、新証明の参照先を照合した。LuaLaTeX で分類六稿、モジュライ稿270頁、研究方針8頁を組版し参照・引用の収束を確認した。分類本体927検証の一括再実行、全頁目視校正、全公表文献との初出性の照合は行っていない。

## 第502版の検証範囲

中心二元核の認定点では、十一の循環語からなる横断変分を (CBII2) の十次元零化空間上で有理関数体上恒等的に検証した。元の飽和像の接方向では aaab 係数が恒等零となる。独立に四つの巡回積の恒等式とその非零四次小行列、および一般の巡回接条件の六ブロック階数計算でも同じ接下界18を照合した。既存の全60座標で一次部が零かつ二次係数−4500の証明書を再計算した。Frobenius係数空間でのKoszul開性は分類主稿の有限終端被覆による可構成性を使う。BILN v1 の§2の基礎体とQuestion 2.13の本文を確認した。打切りの数値は計算していない。

位数三の非等方五成分は両方の97進剰余根と Q(ω) 上の計算で確認した。位数六では四次語の全係数、二つのSchur補の境界の陰函数の単元条件、正交換子の全標識と二つの15次元軌道の包含を検算した。単冪(3,1)負符号の最後の三表は定階数グラフの恒等式とCayley変形で被覆した。0011では退化純関係の三次・四次排除、放物型の全逆twist、非放物型の四新成分の標数零での接階数(44,44,14,2,16)または(44,45,14,1,15)、既知四族の同定と一般自己同型の符号を検算した。

実行した25検証器は code/verify_moduli_ に続く jordan31_minus, jordan31_torus, central_binary_double, central_binary_component, six_positive_commutators, six_ternary_fixed_centre, six_ternary_simple_centre, six_rank_three_component, six_zero_bracket, six_even_markings, six_even_pencils, six_nil_three, six_simple_spectra, six_high_mixed, six_mixed_four, three_central, three_one_commutator, three_zero_commutators, three_nonisotropic（--exactを含む）, torus_0011_cy_singular, torus_0011_cy_parabolic, torus_0011_primitive, torus_0011_one_opposite, torus_0011_cy_mobius, finite_projective_spectra の各 .py。従前192成分の全項目と201成分の両表、一般群、商次元、原稿のラベル・参照を照合した。LuaLaTeXでモジュライ稿253頁と研究方針8頁の参照・引用が収束した。分類本体927検証一括と分類六稿再組版、全頁目視、全先行例の新規性再調査は実施していない。

## 第501版の検証範囲

四次テンソルの一定縮約階数、二次双対から全次数 apolar 商への全射、bar 複体のファイバー階数と有限終端被覆の可構成性を照合した。この引戻しは各剰余体の代数閉包上で行う。全体に共通の有限次数判定は存在定理で、具体的打切りの値は未計算である。

位数六の反転偶五成分では、Clifford 正則列の変形と二元乗法の小行列、二重指標を全係数で検証した。混合階数三の冪零二族の包含では二つの普遍 Schur 補と256個の四次語を、零水平ブロックでは滑らかな Hesse 三次と接階数を、中心線に非自明な指標では六つの Ore 関係の張る空間と二つの接階数を検証した。標数97上の接階数は、別に得た全次数AS性から標数零で積階数44を知った上で、単元ピボットと非零小行列による局所次元上界として使った。

位数三のCY低交換子では十六の一交換子型と零交換子の七型、四つの Gröbner チャート、残余二点の次数五の関係語を照合した。0011の原始四乗根の計算は非退化二面の行列式と退化純関係の有理関数体上の排除からなる。負符号単冪(3,1)では十二の全不変係数と純平方障害を最終版で再実行した。

実行した20検証器は code/verify_moduli_ に続く six_zero_bracket, six_even_markings, six_even_pencils, six_rank_three_component, six_nil_three, six_ternary_simple_centre, three_zero_commutators, three_one_commutator, jordan31_minus, torus_0011_one_opposite, torus_0011_primitive, three_central, six_high_mixed, six_mixed_four, six_simple_spectra, finite_projective_spectra, zero_bracket_component, torus_0011_reduction, torus_0011_opposite, jordan31_torus の各 .py。従前182件を保持し、192件の両成分表・一般群・有理商とスタック次元、証明ラベルと参照を照合した。LuaLaTeXでモジュライ稿239頁・研究方針8頁の参照と引用が収束した。分類本体927検証の一括再実行・分類六稿の再組版・全先行例との新規性照合は実施していない。

## 第500版の検証範囲

正則単冪第一枝では固有線合流による256係数の極限と通常 twist を有理係数で計算し、接階数 (44,44) を確認した。第三枝は全三係数の量子変形、二余剰方向に沿う吹き上げの斉次小行列の最大公約数、第四枝は全係数の微分 Ore 関係と二つの等変導分核の一定次元を再現した。(3,1) のトーラス部分では二つの三次 CY 変形と (44,42), (44,43) を有理数上で検算した。

0112では三次テンソルの全線形条件、鉛筆の合流、二つの交差積の全域 AS 表示、各 (44,44,14,2,16) を確認した。0011・0112同時標識の全支持選別、0011の八乗根の四位相、E族の (44,45,14,1,15) を検算した。位数三の中心拡大では標数97の両根の非零小行列を用い、AS性による標数零の積行列の階数44を前提にして接次元上界を持ち上げた。独立に Q(√−3) 上でも二点を照合した。位数六・重根では混合階数四・五・六の原典の全許容表、有限文字格子および四次語を点検した。

実行した19検証器は code/verify_moduli_ に続く regular_unipotent_1983, regular_unipotent_quantum, regular_unipotent_ore, regular_unipotent_third_local, regular_unipotent_cy, regular_unipotent_top, jordan31_torus, torus_0112_complete, tori_0011_0112, torus_0011_opposite, three_central, six_high_mixed, six_mixed_four, six_simple_spectra, torus_0012, torus_0112, torus_0123, torus_0124, finite_projective_spectra の各 .py。従前176件の全項目、182件の一般群・両成分表・有理商とスタック次元の一致を確認した。モジュライ稿224頁、研究方針8頁を LuaLaTeX で組版し、参照・引用が収束した。分類本体927検証一括、分類六稿の再組版、全頁の目視校正、包括的新規性の照合は今回の対象外である。

## 第499版の検証範囲

正則単冪型では Q(i) 上で巡回核を求め、添字和六に残る直線の平坦化階数 9,6 を確認した。体積で規格化した対称行列の Schur 補の全成分、四係数源の消去と中央化群の作用を有理係数で再現した。第二行の twist 前後で (44,45,14)、量子三空間の巡回 Ore 点で (44,43,14,2,16) を検算した。全次数の AS 性は、PBW の重なりと四次縮約、または自己同型 Ore 拡大による。位数六・四単根の全標識につき FH の指標格子の指数三と真の中山を検証し、CH, CN, PH, QH を原分類の全群と照合した。

再現コマンドは python3 code/verify_moduli_regular_unipotent_top.py、python3 code/verify_moduli_regular_unipotent_cy.py、python3 code/verify_moduli_six_simple_spectra.py、python3 code/verify_moduli_quantum_base_ore.py。前版169成分の全項目が保たれ、176件の両表・二つの商次元・一般群が一致した。LuaLaTeX でモジュライ稿209頁と研究方針8頁の参照・引用の収束を確認し、変更した研究ノートの冒頭も組版した。Pym の乗法と BILN Table 8 の六関係を有理係数のパラメータ上で照合した。分類本体の927検証一括、六稿・研究ノート全文の再組版、文献新規性の全件再判定はこの版では実施していない。

## 第498版の検証範囲

トーラス重み分解について、重みの異なるブロックの固有値分離、四次テンソルの非共鳴、互いに素なモニック因子を取るエタール近傍での再構成を点検した。単冪四型については射影群の成分数の一様有界性、対数の多項式表示、各冪の階数の特殊化方向を検討した。定理の適用対象はいずれも全許容 AS 点の飽和閉包である。正則単冪型では四次の巡回固有空間上の Jordan 核を Q(i) 上で直接再構成し、零ウェイト軌道の別計算で次元12,12,10,10を確認した。

Iyudu–Shkarin の三次元通常分類の26行から17次元以上を与え得る五行を抽出した。T7を含む二変数導分族で量子変形の全六式の特殊化を再現し、有理点で五階数44,42,12,5,17を確認した。重み0112では44候補からの有限還元、八標識の同定および Q(ζ₁₆) での支持487の二階数44,45を検算した。再現コマンドは python3 code/verify_moduli_binary_derivation_smoothing.py、python3 code/verify_moduli_torus_0112.py、python3 code/verify_moduli_regular_unipotent_sources.py。

前版168件の全項目を保持し、追加後の169件について関係次元・有理商・スタック次元の二つの表と全群の記載を照合した。LuaLaTeX でモジュライ稿204頁・研究方針8頁・変更した研究ノート冒頭2頁を組版した。参照・引用の収束を確認した。分類六稿・atlas全標本は第497版で検証済みの入力に変更がない。既存分類の927検証の一括実行、全頁の目視校正、文献に対する包括的新規性の判定は今回の検証に含まれない。

## 第497版の検証範囲

負恒等中山・混合階数五の四 Jordan 型を全交換子数で照合した。対向型では有理試験点で余接二次障害の二列の小行列式が16となることを再現し、二つの既約枝と明示的なAS族を同定した。符号対合・可逆鉛筆では全混合語の巡回式、接線への特殊化、二つの有理点の階数 (44,43) を再現した。位数十二の成分性には97での単根、可逆分母と単元ピボットによる標数零への持上げを用いた。全次数の正則性には各族の Ore 表示および分類稿の全係数定理を使った。

変更・追加した10個のモジュライ検証器を実行した。verify_moduli_ に続く名前は atlas（--source-root .）、clifford_twist_recognition、initial_automorphisms、mixed_five_complete、one_commutator_rank_five、order_twelve_hesse、signed_invertible_pencils、torus_0011_reduction、torus_0012、torus_0013。すべて code/ 内の Python ファイルである。さらに verify_triple31_ore.py、verify_scalar_minus_zero_rank_five_complement_u_only.py、verify_moduli_torus_0124.py、verify_moduli_finite_projective_spectra.py を実行した。atlas 全91チャート・215標本、47原典の blob、38索引行が一致。全38参照のうち10参照は部分抽出である。

従来158件を保持し、74件に一般全群を補記した。台帳と二つの表示表で168件の次元・商が一致した。主稿と五詳論を連動組版して外部参照を確認し、モジュライ稿199頁と方針8頁も LuaLaTeX で参照・引用が収束した。成分表は改頁できる表に変更した。分類本体の927登録検証の一括再実行、全頁の目視、公表上の新規性の全件照合は行っていない。

## 第496版の検証範囲

有限射影群の局所定数性は証明による。トーラスの重みは35個の四次多重度から整数列挙し、各二次関係の重み多重集合を Euler 式と完全対合で検証した。位数5・10では支持と固有文字を標数零で計算した。全次数の正則性には分類稿の PBW、Koszul filtration、Ore 拡大または正則な twist の定理を用いる。

変更した18検証器を再実行した。atlasは89チャート・208標本・45原典のハッシュ・38索引行を照合した。主論文と五詳論を3巡、モジュライ稿183頁と研究方針8頁を各2巡組版して参照と引用の収束を確認した。台帳の前版92成分を保存し、二種の商次元と原稿の成分表を照合した。

分類本体の登録927検証一括、外部査読、包括的な新規性確認は未実施。

## 第495版の検証範囲

原始八乗根二重型の二参照を抽出した。全38参照で全表示28・部分8・未抽出2。83チャート・194標本を検算した。 固定原典42ファイルと索引38行を照合した。変更範囲の検証器6本を再実行した。モジュライ稿161頁と研究方針8頁をそれぞれ二回組版し、参照の収束を確認した。

`code/verify_moduli_quarter_secants.py`、`code/verify_moduli_mixed_five_three_entry.py`、`code/verify_moduli_mixed_five_three_conic.py`、`code/verify_moduli_mixed_five_xp_twists.py`、`code/verify_moduli_cy_double_split_remainder.py` で標数零の階数と係数特殊化を照合した。全次数の正則性には各原表の Koszul 証明または表示に対する Ore 拡大定理を用いた。分類本体の登録927検証の一括再実行、外部査読、包括的な新規性評価は未実施。

## 第494版の確認範囲

Jordan 型十三表の被覆では、Hensel の単純根から標数零の形式曲線を構成した。特異な基底変換の後も誤差の付値下界を管理し、偶トップの全100成分と奇作用素が所定の正則点を与えることを確認した。統合時とは別の検算で全256成分から同じ六平面を復元した。有限次数までの形式解だけを根拠としない。

新規の厳密検証器は code/verify_moduli_mixed_five_jordan_collision.py、code/verify_moduli_cy_external_components.py、code/verify_moduli_cy_external_square_deformation.py、code/verify_moduli_cy_exceptional_diagonal.py。拡張した code/verify_moduli_nil22_retwists.py で例外の有限群作用・反復 twist・位数3と5の両点の接次元18・16を照合した。各族の全次数正則性の根拠は分類稿の Koszul filtration、可換二次完全交叉の双対、Ore 拡大、twist による保存を区別して本文に記した。

位数十の全支持三曲線は code/verify_moduli_order_ten_dense_components.py で円分体上の全接行列を検算した。三つの認定点の階数は全て (44,44) である。第一曲線の既存 Clifford 成分との一致は原典の全係数の四式から従う。有限体151での別計算も三点で一致した。三交差余補曲面の次課題用の一点は code/probe_moduli_mixed_five_three_entry.py として区別する。

原始八乗根三重型では二つの参照行を同じ係数チャートに統合した。三次テンソルと線形作用の方程式、関係六平面の全係数の復元、および三生成元族の正則性入力を照合した。code/verify_moduli_atlas.py --source-root . で固定原典29ファイル、CSV全38参照、72チャート・94標本を再検証した。機械抽出は全表示26・部分8・未抽出4である。分類本体の927件の一括再実行、分類六稿と研究ノート全文の再組版、人間による確認、形式証明、外部査読、包括的新規性確認は未実施。


第491版から変更・追加したモジュライ関係の全18 CLI（次課題の探索1本と atlas を含む）を最終ファイルで再実行し全て合格した。旧モジュライ稿の74成分記録を保持し、機械台帳・論文・現行ノートの三つの集計が88で一致した。独立稿の233ラベルは一意で参照先は全て解決した。LuaLaTeX でモジュライ稿156頁と方針8頁を参照安定まで組版し、研究ノートの更新した冒頭も抜粋組版した。

## 第493版の確認範囲

共有平方18次元像と非共有二平方交差表の19次元成分への包含、三・四交差および体積1/8の対角二交差の被覆、釣合い族の例外・共鳴面、二つの Ore 成分を精査した。二つの Ore 族の全次数正則性には自己同型と導分による拡大を用いた。接次元と像次元が一致する一点で、別の既約族の包含先まで決める補題を独立稿に記した。高次障害が残ることを仮定していない。

新規検証器は code/verify_moduli_cy_cross_support.py と code/verify_moduli_nil22_retwists.py。拡張した code/verify_moduli_cy_full_cross_component.py、code/verify_moduli_mixed_five_two_squares_closure.py、code/verify_moduli_mixed_five_xp_closure.py と合わせて実行した。両稿を参照安定まで LuaLaTeX 組版した。機械台帳の各成分を独立に数え直し、81と次元分布の一致を確認した。対象は指定した全係数恒等式、例外点での階数、Grassmann 射の特殊化、固定点での接写像である。全927件の再実行、独立した人間による確認、形式証明、査読は未実施。


## 混合階数四・五と少数交換子（研究第492版・モジュライ稿15）

変形族では一般ファイバーの同定、特殊点での六関係の独立性、全許容係数の被覆を確認した。冪零二ブロックの接空間の上界は Laurent 多項式環の単元小行列式で全点に成立する。CY 共有平方二符号は二つの認定点で関係像次元・局所次元・接次元が17で一致する。通常同型と一回の自己同型 twist を区別した。BILN v1 Remark 5.14 と BI v1 §6 の既知族・離散不変量の比較を参照した。新しい代数族や包括的な先取性は主張しない。

新規CLIは code/verify_moduli_ に nil22_matching_axes.py, nil22_tangent.py, nil22_twists.py, cy_shared_square.py, cy_two_commutator_closures.py, mixed_five_two_squares_closure.py, mixed_five_xp_closure.py を続けて実行する。係数は有理数・ガウス有理数またはその有理関数体である。四交差の19次元成分と外側係数の両境界を cy_full_cross_component.py と cy_outer_specializations.py で、釣合い三固有値の19次元成分の正則開と接次元を mixed_five_two_squares_closure.py の後半で検証した。全次数の正則性の入力は各正規形の分類稿にある。有限階数計算は像・接空間および係数恒等式の検証を担う。上記9検証器を統合側で再実行した。モジュライ稿・研究方針を LuaLaTeX で参照が安定するまで組版した。分類本体の927件の一括再実行・分類六稿の再組版・人間の確認・形式検証・査読は今回未実施。

## 第491版の確認範囲（研究第491版・モジュライ稿14・2026-12-03）

**数学の状態。** [独立稿](../papers/as4-moduli.tex)に、相異なる74成分の個別次元認定を置く。次元分布は24:2、23:2、22:1、21:2、20:1、19:4、18:5、17:6、16:14、15:37である。W_aは一意な19次元Z_axに余次元2で真包含する。中心二元核第二型の17次元Z_cbを非零二次障害で認定し、第一型の全像をZ∞へ含めた。零交換子・非零半単純(2,2)の全AS通常像閉包はZ_ax∪Z∞∪Z_cb、次元19・17・17に尽くされる。全成分数下界は74だが、全AS4の網羅・総数・大域最大次元・包括的新規性は未確定である。全自己同型twist像の分解も通常像の網羅と区別する。

| 主張 | 証明と適用範囲 |
|---|---|
| MOD-056：Z_axとW_aの唯一包含 | 滑らか既約5次元の全AS源、W_a点との同定、QQ階数μ44・Θ41・O15・P5・OP19。X3正則点の一意な局所成分からW_a全体の唯一包含・余次元2。一般Aut1・商4・スタック3。 |
| MOD-057–058：横断源・重根二曲線 | 横断候補の全像閉包=Z∞、AS部分も稠密。重根二曲線の全許容係数はエタール変形でZ∞へ入る。両二次積二次元の全AS通常像閉包=Z_ax∪Z∞。候補全域のAS性は未主張。 |
| MOD-059：中心二元核第二型Z_cb | 滑らか既約3次元全AS源。QQ階数44/42/15/3/17。全60方向で一次部零の単一Schur成分に二次係数−4500、対応45minor係数16875/4。42式の形式消去で局所次元17、接次元18。全係数源の既約性・稠密正規化からλ²+1=0境界も含む。局所一意性・被約性は未主張。 |
| MOD-060：中心二元核第一型⊂Z∞ | 中心積とエタール平方根の全係数変形、固定minor−(1−s²f₊f₋)²、256端点係数。源の既約性でm=0・F=0も包含。像15・一般Aut2・商1で独立成分には加算しない。 |
| MOD-061：全半単純(2,2)c=0層 | 原典DOUBLE_AXESの全被覆とMOD-056–060から通常AS像閉包=Z_ax∪Z∞∪Z_cb。Q_W退化排除、平面交換、F=0、λ²+1=0を含む。全twist像は範囲外。 |

**証明の点検。** 全域AS性は原典の全係数Koszul/Frobenius証明を入力し、有限次数の数値を十分性にしない。matching-axes原典の十個の左イデアルcolonと全次数比較、源の滑らかさ、W_a全体の唯一包含、横断源のAS部分の稠密性、重根核の変形をrootと別AI担当が点検した。中心二元核の原典 `SCALAR_MINUS_ZERO_FOUR_CENTRAL_BINARY.tex`（blob `8d6b82fcd2871f640ec3988a848d63c78f8e32ee`）の全表示・通常同型作用を照合し、第二型のmonic Gröbner基底による全源既約性、σ=0境界、既知73成分との分離、三成分被覆を独立に点検した。二次障害は保存済み接行列を再利用しない別のKronecker/Schur構成でも再現した。人間の確認・形式証明・外部査読は未実施である。

**実行した厳密計算。** 同じ研究再開の中で次の5 CLIをrootが実行し全PASSした。中心二元核の2 CLIは研究491の新規資産であり、他の3 CLIの有効な結果も保持する。Python 3・SymPyを用い、ネットワーク・浮動小数点・外部入力を必要としない。固定JSONは読み取りだけを行う。

| 再現コマンド | 実際の確認範囲 |
|---|---|
| `python3 code/verify_moduli_matching_axes_component.py` | 全係数Gram、固定minorとSchur式、純交代0/純対称2、QQ階数44/41/15/5/19、実K4、W_a点の全256係数と全Q=1切片の96係数。 |
| `python3 code/verify_moduli_transverse_infinity.py` | 全係数rank6 minor・Schur式・巡回性・一次縮約4独立。QQ階数44/43/15/5/17、実K4、S∞点との256係数と六関係。 |
| `python3 code/verify_moduli_tangent_binary_smoothing.py` | 両型の中心積、平方根曲線、部分転置・Schur式、端点256係数、固定minor、四因子軸分離。 |
| `python3 code/verify_moduli_central_binary_component.py` | 全係数巡回Gramと六関係、純射影minor、QQ階数44/42/15/3/17・固定minor、真の中山−I・奇(2,2)。整数D、全Schur Jacobian=Θ、一次部全零の行41、二次係数−4500・45minor係数16875/4。BILN O切片と平方付加項の96係数同定。 |
| `python3 code/verify_moduli_central_binary_first_smoothing.py` | CBI2–CBI10の中心積・平方根曲線・Schur恒等式、混合rank4、固定6minor、256端点係数、全源minor−1、四軸分離。QQ階数44/41/14/3/15。 |

**次課題の探索計算。** `python3 code/probe_moduli_nil22.py` は ξ=i、(h₁,h₂,g₁,g₂,L)=(2,3,5,7,11) のQQ(i)点でμ44・Θ41・O15・P5・OP18を返す。これは接次元19と18次元通常像の差を示す計算的観察であり、成分認定・含有成分の決定・全係数変形の証明ではない。新しい成分数へは加算しない。

### 半単純二対二・一交換子層で維持する検証入力

通常Z22(18)、全相対Aut10/8成分・全twist次元18、例外トーラスZ_tor,22(15)、境界CYのZ22,CY(16)、境界c⊂Z_secと17次元W_aの非包含の証明を保持する。対応する `verify_moduli_semisimple_two_two_component.py`、`verify_moduli_semisimple_two_two_boundary.py`、`verify_moduli_sem22_relative_aut.py`、`verify_moduli_semisimple_two_two_torus.py`、`verify_moduli_semisimple_two_two_boundary_swap.py`、`verify_moduli_semisimple_two_two_boundary_component.py`、`verify_moduli_sem22_residual.py`（全て `code/`）の有効なPASSを入力として保持する。今回この7 CLI全体を再実行してはいない。W_aの六関係と固定点の実K4は新検証器から改めて再構成した。

### 半単純三対一層で維持する検証入力

全AS像閉包=Y∪Z_zb、縮約階数1の全AS像閉包=T2、階数2の全有限双対像⊂Yの証明と、次の16検証器の有効なPASS結果を保持する。今回この16 CLI全体は再実行していない。全次数の障害・開条件・像包含は本文の証明による。

| 再現コマンド | 結果 | 実際の確認範囲 |
|---|---|---|
| `python3 code/verify_moduli_rank_one_degenerate.py` | PASS | 一般係数の余因子・対合復元・曲率、エタール方程式の非零微分。非対角二元ブロックを含む5有理標本の全256係数と縮約階数(4,6,4)・対称入力全射性。 |
| `python3 code/verify_moduli_rank_four_binary_square.py` | PASS | 一般Pの特異二元形式正規形で全81水平対合・曲率、六入力Gram行列式−cλ⁴と逆ブロック、対称入力minor、二本の関係と平方恒等式。 |
| `python3 code/verify_moduli_rank_four_invertible_k.py` | PASS | 有理関数体上の全係数曲線、端点分母−h detM、Schur逆式、全9曲率成分、全81水平対合の極の消去・端点一致、一般二元曲率α/t。 |
| `python3 code/verify_moduli_rank_four_isotropic.py` | PASS | 全6曲率成分、Gram行列式と必要逆ブロック、81水平対合、全256トップとGram復元、端点・P(s,s)の一次変化、有理標本の縮約階数・対称入力全射性。 |

| 再現コマンド | 結果 | 実際の確認範囲 |
|---|---|---|
| `python3 code/verify_moduli_singular_central_reduction.py` | PASS | 縮約階数0/1/2の既存3例をQQで再構成。増補階数r+1、乗法階数1,4,4,1、中心商132、水平二関係と交代射影階数r、階数2例の七入力Gram階数6とminor4。全域性は本文で証明。 |
| `python3 code/verify_moduli_rank_one_nondegenerate.py` | PASS | 一般対称Jの曲率・階数一更新・随伴行列公式、s=0のエタール微分、T2種点の全256係数、Witt Gram復元・J0階数3の微分逆・非対角Bを含む階数2変形。 |
| `python3 code/verify_moduli_missing_line_smoothing.py` | PASS | 二変数曲率と基底行列式、一般Qの全81水平係数の正則極限と3種の四列minor、中央係数極限、H階数1の有理復元とSchur行列式、等方欠落線の全係数恒等式、κ=0例の平方関係所属。 |
| `python3 code/verify_moduli_semisimple_recognition.py` | PASS | 巡回70次元・反転偶55次元・反転奇15次元、sl4の15基底について全256係数と逆写像係数3/4、中心性の全対合恒等式。 |
| `python3 code/verify_moduli_rank3_koszul.py` | PASS | 元の六関係から実二次双対を再構成し、Hilbert列14641とE5=0、全乗法、二次関係の作用素恒等式、Frobenius対合、QQ(i)上の12右イデアルの全次数コロンを検証。 |
| `python3 code/verify_moduli_rank_five_hilbert.py --full-certificate` | PASS | 次数5の1024×1536関係行列rank965、商次元59、独立59汎関数を二つの厳密計算法で照合。指数増大・退化の実装は別検証器へ集約し重複させない。 |
| `python3 code/verify_moduli_singular_geometry_rank_zero.py` | PASS | 曲率の全記号恒等式、一般独立性のVandermonde式、d=0公式、三係数対角源の全256係数・階数6分解、種点μ44・Θ39・軌道15、三平方への全六関係・変換det−it0t1t2・γ=detG/∏b・稠密開の非空性。 |
| `python3 code/verify_moduli_singular_schur_candidate.py` | PASS | 二具体点の実二次双対E3=4/E4=1/E5=0、元トップ一致、μ44/Θ39/軌道15。階数5のA5=59、階数3の次数6までのHilbert一致、既存階数3曲線と固定Gram minor−1/2。AS性の全次数証明は別の12イデアル検証器・本文を参照。 |
| `python3 code/verify_moduli_semisimple_coefficient_cover.py` | PASS | 巡回70係数の制約rank28、42係数の全線型核と全256係数、中心・水平反転恒等式。 |
| `python3 code/verify_moduli_three_square_boundary.py` | PASS | 色コサイクル、全係数六関係と完全交差双対、全256トップ、D階数3の因数分解・固定minor、(i,i,i)の具体点同定。 |
| `python3 code/verify_moduli_two_square_boundary.py` | PASS | 全記号恒等式・Δ・固定minor・u=0変換、三有理点の実二次双対、縮約階数1でD階数3/4、一般点の飽和微分rank19。 |
| `python3 code/verify_moduli_rank_five_boundary.py` | PASS | 元の六関係・追加簡約の所属・17全曖昧性・自由語・導分二乗恒等式、全256退化係数と端点minor4。全次数指数増大は本文の自由部分代数の議論と合わせる。 |

**範囲と整合性。** 分類本体477と927登録検証、分類・公表・移行・簡素化キューを保持する。基準STATEと比較し、変更されたトップキーはversion・progress・last_checkpoint・moduliだけである。新2検証器はSTATE.moduli.validation_commandsへ追加し、分類用927へは加算しない。nil22小試験は探索計算として別に記録する。モジュライ稿203ラベルは一意で237参照が解決し、基準版195ラベルを全て保持する。手動式タグ328個にも重複はない。新規3 Pythonソースの構文検査と `python3 scripts/research_context.py --json` はPASS。後者は研究491・MOD-007・モジュライ進行中を返す読み取り専用の入口確認である。全927検証、全終端の再監査、atlas全体の再実行は未実施。atlasの38参照・全表示24・部分8・未抽出6・71チャート・92点は変更しない。

**一次資料と新規性。** BILN v1 Remark5.13・Table7のCentral Extensions Twist、Table6のOの六関係を一次本文で確認した。前者の純対称関係次元≥3によりZ_axとの相違を得る。Z_cbのf=g=0切片はOのh_lit²(f_lit−1)=1部分族へ明示同定し、一般二係数は一関係への平方項付加に対応する。全公表族の照合・初出性は未確認である。詳細は [CURRENT_COMPARISONS.md](literature/CURRENT_COMPARISONS.md)。原典の全係数AS入力と有限計算、部分族の既知性と全族の新規性を区別する。

**組版と環境。** 現行モジュライ稿135頁と研究方針8頁をLuaHBTeX 1.18.0でそれぞれ2回組版し、参照安定を確認した。エラー、overfull/underfull box、欠字、未解決参照・引用は0件。モジュライ稿の数式しおりのhyperref警告2件、方針の既存日本語フォント警告2件は残る。rootは全135頁の一覧画像を確認し、別AI担当は要約1–2頁、一般補題6–7頁、新規本文118–123頁、集約・再現性131–134頁と方針全8頁を140dpiの各頁画像で確認した。見切れ・重なり・欠字・未解決表示は認めなかった。再現コマンドは `python3 code/build_pdfs.py --only as4-moduli research/plan_ja`。分類六稿の連動組版と研究ノート全文の再組版は今回未実施。既存の一時TeXクラス・フォント・マップを探索パスへ補った環境で実行し、repoのcommon.tex・latexmk・エディタ設定は変更しない。

**保存。** 対象repoの通常main保存、共有research-hub-okawa更新、個人research-hub索引更新を別々に読み戻して確認する。PDFはGit追跡しない。

## 分類本体の構造的結果に対する有効な確認記録（数学第477版・2026-12-03）

全分類の既存の結論、分類キューの `complete` と `next_task_id=null`、既存927登録検証を保持する。現在の構造的整理は、相互零積対による通常融合積の認識、共通底への非平坦性の障害、左右自由な正則因子による構成を区別する。主論文とSの本文に命題・証明を置き、`CLAIMS.json` に適用条件・依存・限界を記す。以下の確認は具体的な局所結果についてのAIによる論理点検と厳密計算であり、全分類や全終端の独立監査ではない。

### 融合積の認識・非平坦性・正則性の確認

**通常融合積の必要十分条件。** [主論文の帰結](../papers/sections/as4-consequences.tex)で、二次代数 $A=T(V)/(R)$、$\dim V=4$ の独立な相互零積対 $\alpha\beta=\beta\alpha=0$ と、異なる二つの三次元超平面から生成される実部分代数 $C,D$ による通常融合積表示との同値を証明した。$L=\ker\alpha$、$M=\ker\beta$、$S=L\cap M$ に対する $R\subset L^{\otimes2}+M^{\otimes2}$、関係の分解、両方向の普遍写像を別AI担当が点検した。固定した $C,D$ において、共通底に必要な追加二次生成元の最小数は

$$
g=\dim R-\dim(R\cap L^{\otimes2})-\dim(R\cap M^{\otimes2})+\dim(R\cap S^{\otimes2})
 =\dim\frac{C_2\cap D_2}{\operatorname{im}S^{\otimes2}}
$$

である。必要性・十分性・最小性を同じ関係空間から確認し、$g=0$ の場合に限って共通一次部分だけで生成した底を使える。二次性を外した代数への一般化や、因子・共通底のAS正則性、平坦性はこの認識だけから結論しない。

**非共有二平方の全有限チャート。** 同じ[主論文本文](../papers/sections/as4-consequences.tex)で、対称射影の二ブロック条件から全ての独立相互零積対を列挙した。正則域 $t\ne0$、$F_-F_+\ne0$、$F_\pm=p(t\pm1)^2+2$ において、通常の二超平面融合積表示が存在する必要十分条件は $p\ne0$ である。存在時の二つの非順序対は

$$
P_{p,t}(s)=pt(s^2+1)+[p(t^2+1)+2]s=0
$$

の相異なる非零根で指定され、判別式は $F_-F_+$、二対を交換する被覆の対合は $s\mapsto s^{-1}$ である。両因子の二次関係数は一、共通一次部分の二次関係数は零で、$C_2=D_2$ は八次元、$g=4$ となる。根チャートで明示した二つの五次小行列式と一つの六次小行列式は、正則域の全点で単元となる因子だけを持つ。従って一般値の階数を特殊値へ移した推測ではなく、$t=\pm1$ を含む全許容係数の主張である。全対の網羅性と二次元数の帰結は本文の証明を別AI担当が点検した。

**任意の共通底に対する非平坦性。** 上の $p\ne0$ の正則域では、自然写像 $C*_B D\to A$ が同型となる任意の共通次数付き部分代数 $S\subset B\subset C\cap D$ に対して、$B_1=S$ は二次元、$B_2=C_2=D_2$ は八次元である。これは融合積の二次関係数の上界から従う。最小自由被覆の次数二で $10\to8$ の全射を取り、核が次数二から始まることにより、$\operatorname{Tor}_1^B(k,C)_2$、$\operatorname{Tor}_1^B(C,k)_2$、$D$ に対する同じ二群の次元は全て二となる。四つの等式と左右非平坦性の証明を別AI担当が点検した。AS三次元性や加群としての有限生成性は使わない。従って有限チャートの全正則域に左右自由階数二の構成を適用することはできず、既存の十三イデアルによる正則性証明を保持する。$p\to0$ で零積対が射影的に一致するという記述は補助データの退化であり、AS正則性の失敗とはしない。

**正則因子による全係数構成。** [Sの共通判定と融合積](../papers/sections/spectra-opening.tex)では、四乗根三次トップ第一族の全 $h\in\{1,-1,i,-i\}$ と全係数、第二族の全 $\alpha^2+i\delta^2\ne0$ と指定された全 $H$、三重負・単純正の四次表の五行へ左右階数二の定理を適用する。四次表では $m\ne0$ と元の $h,p$ の条件だけを使い、$a,d,l$ に追加条件を課さず、$1+m^2=0$ も除かない。各因子の正則性を量子多項式環へのtwistまたは対称三二次式の無平方性から独立に証明し、その後、抽象的な $B\oplus B(-1)\twoheadrightarrow D$ とHilbert級数の一致から埋込み・左右自由性を同時に得る。接合元の正規性、左右生成、Gorenstein指数 $4,3,3$、元の六関係への両方向の復元を別AI担当が点検した。元のAS4正則性を因子の十分性に逆用していない。

### 現行でも使用する独立な入力

- **二対合Koszul判定。** [Fの二補題](proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex)は、六つの全次数左コロンと二つの完全対合から、平面イデアルのHilbert級数、超平面コロンの全次数一致、無限族も許すKoszul filtrationを順に導く。Frobenius性・中山条件・有限周期はこの判定の仮定ではない。AS正則性への復元には有限Frobenius性を別に用いる。二重帰納と各次元計算を再点検し、同判定の適用を全係数分類の再監査とは扱っていない。
- **巡回核の分裂。** [Qの核命題](proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex)は、二正規化チャートの256巡回成分・66未知係数を、有理定数ピボットと二つの行列式1の操作で階数54の分裂形へ移す。$L=(I-iP)L_0$、$P^2=I$ とその逆を用い、核が自由階数12の直和因子で任意の係数拡大と可換することを確認した。独立点検では残余二行が全列で正確に $wR,(uw-1)R$ になることも検算した。第一形式の $t\ne0$ と $t=0$ の二記述から、三変数環全体の単一基底を主張しない。
- **独立な正則種点。** [Qの種点補題](proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_BINARY_ZERO_COMPLETE.tex)は、明示六関係と巡回トップ、元の二次双対の次数0から5、全平坦化、11イデアルの全次数コロンから一つの正則対象を構成する。候補全消去・外部所属証人・第一形式のAS定理を存在証明に使わない。二次有限エタール補助環が分裂する場合も各体因子で判定し、忠実平坦なTor基底変換で降下する。存在証明と、候補被覆を使う一意性・自己同型群の決定を区別する。

### 実行した厳密計算

repoルートからの再現コマンドは次の通りである。巡回核の検証器は証明書を出力するため、固定証拠を上書きしない隔離コピーで実行した。

```sh
python3 code/verify_semisimple_hyperplane_amalgams.py
python3 code/verify_two_squares_amalgam_geometry.py
python3 code/verify_scalar_quarter_independent_seed.py
python3 code/verify_scalar_quarter_two_point_balanced_nondeg_uniform_kernels.py
```

| 検証器 | 実行結果 | 実際に確認する範囲 |
|---|---|---|
| `verify_semisimple_hyperplane_amalgams.py` | 0.730秒、PASS | 二つの三次トップ係数表から六関係を再構成。第一族の定数小行列式、第二族の二チャート、四次五行の自己同型と対称化、27個の接合元の交換恒等式を記号係数で確認。証人の分母は1または $m$。 |
| `verify_two_squares_amalgam_geometry.py` | 0.897秒、PASS | 元の係数行列から六関係を復元し、零積評価、二次式の判別式、根チャート、全係数の階数 $5,5,6$ を示す三つの小行列式を確認。全零積対の網羅性は本文の手証明であり、このコードだけの結論ではない。 |
| `verify_scalar_quarter_independent_seed.py` | 6.23秒、PASS | 元双対のHilbert列 $(1,4,6,4,1,0)$、全平坦化、四つの一次核と四周期、11イデアルの全コロン、197回の小行列反転のノルム非零を再構成。独立担当が明示行列 $M/60$ の全36成分との一致も照合。 |
| `verify_scalar_quarter_two_point_balanced_nondeg_uniform_kernels.py` | 隔離実行、両チャートPASS | 元巡回式と独立左巡回式、全残余行零、自由行の単位行列、パラメータ分母なし、定数小行列式 $32768,-524288$、二回の可逆Bezout操作を確認。 |

新しい二検証器は有限点の標本・外部資産・既存証明書を使用せず、PythonとSymPyによる恒等式検算である。因子の全次数自由性、融合積の普遍性、Koszul性・AS正則性、Torの非消滅は本文の証明を要する。独立種の計算はSymPy・python-flintと既存補助ソースを使い、有限体はピボットの位置選択だけに用いる。階数上界、包含、全行再構成は元の標数零係数環で確認する。固定された計算入力・証明書は変更していない。

### ソース構造・固定参照・組版

`python3 code/verify_paper_series.py --json` はPASS。再帰的証明源1570件を各一回保持し、3469ラベル・1454参照キー・55引用キーを検査してエラー0である。第476版からの新しい証明本文は `papers/sections/as4-consequences.tex` と `papers/sections/spectra-opening.tex` に統合し、`research/proofs/` の1570証明源とその固定aggregate digestは変更していない。これはソース構造の静的検査であり、全1570証明の数学的監査ではない。

`texlua papers/proof_rewrite.lua --check` を既存TeX環境のTEXMFを明示して再実行し、89行分割規則・121適用範囲規則の原文一意一致、印字トークンの保持、層間非重複がPASSした。分類用のtasks・task_order・927登録検証の設定と、complete・next_task_id=null・未投稿状態の不変も確認した。他研究の固定した旧本文、入力取得の制約は保持する。これらの構造検査を数学的検証や全稿組版と同一視しない。

LuaHBTeX 1.18.0の既存環境で、主論文の融合積認識・非平坦性の節5頁、Sの共通定理と拡張構成7頁、Introductionの新しい比較段落1頁、現行ノートの変更節2頁、研究方針4頁を局所組版し、PDFとSyncTeXを生成した。計19頁を110dpiの画像で全頁確認し、長い五行表、数式、式番号に欠字・切れ・重なりがないことを確認した。新しい長い座標表示は二行へ分け、方針ではファイル名の途中での改頁と末尾一行だけの頁を解消した。最終方針の第1・2頁は先に確認した画像と同一、第3頁も確認済み画像と同一で、第4頁は再表示して本文と頁番号の分離を確認した。

最終の全五PDFでhbox超過・不足・欠字は0。研究方針には日本語フォント倍率とfeatureの既存警告2件、S抜粋には旧式の\rmによる警告1件がある。抜粋の未定義参照・引用は、各抜粋の外にある実在の13ラベル・2文献に限り、仮番号は付けていない。これらの所在は六稿全体の静的検査で照合済みである。局所組版の参照未解決を、六稿の連動ビルドが済んだとは扱わない。

ローカルのformat・TEXMF・HaranoAjiフォントの所在を環境変数で指定し、repoのcommon.tex・latexmk・エディタ設定は変更していない。今回の結果は変更箇所の組版と表示確認であり、現行第477版の全六稿の連動組版、全ノート、全技術稿の頁数や相互PDFリンクの再検証ではない。

### 一次資料と未実施事項

Koszul filtrationの一般判定はPiontkovski, *Noncommutative Koszul filtrations*, Definition 4・Proposition 2.1の既知結果として用いる。既存の原文確認範囲には同箇所（pp. 7–8）とQuestion 7.3を含む。Jun Zhang, *Artin–Schelter regular algebras, subalgebras, and pushouts*, v2についてはDefinition 1.2・5.1、Lemma 5.2、Corollary 5.3、Theorem 5.10、Lemma 8.1の確認を基盤とする。同論文のtype Aに関する構成と、本稿の重み $1,1,2$ の共通底に次数二生成元を許す構成の仮定を区別する。一般の融合積認識、必要な二次接合元数、非共有二平方の全対分類・非平坦性を同論文の明示定理として帰属させない。具体的な比較は [CURRENT_COMPARISONS.md](literature/CURRENT_COMPARISONS.md) に置き、今回の構造結果の独立した新規性・優先権は未確認とする。

全927登録検証、分類六稿の連動組版、研究ノート全文の組版、候補全分類・外部大容量証拠の再生成、全終端の独立再監査は今回実施していない。人間の共同研究者による数学的確認、形式証明、外部査読、新規性の網羅的調査も未実施である。公表範囲・著者・投稿の状態は変更せず、原稿は未投稿とする。

以下は、現行でも利用する基盤資料・証拠の確認範囲を記す。そこにある過去の全稿組版や計算の成功を、変更後の全文に対する今回の確認としては扱わない。

## 既存の数学第475版・編集運用版18の確認範囲（2026-12-01）

主論文は [papers/as4.tex](../papers/as4.tex)。短い主定理は「対象は $\nu_C^4$ がスカラーとなる対象 $C$ の一回の自己同型 twist で得られる」である。精密な係数被覆・全許容点の十分性・全同型は [全体分類](proofs/GLOBAL_CLASSIFICATION_ATLAS.tex) に保持した。主論文と、スペクトル・CY・負恒等・四乗根・第一形式の五詳論の分担は [series.json](../papers/series.json) にある。非Koszul例の独立稿も保持した。

### 主定理と引用の確認範囲

- **主張の短縮。** $\nu_C^4=\alpha I$ なら $t^4-\alpha$ は重根を持たず、中山は半単純。四次トップに対する $\nu_C^{\otimes4}w=w$ から $\alpha^4=1$ なので $\nu_C^{16}=I$ が従う。独立の別条件として重ねない。最小解消の有限階数性も Mori–Smith Proposition 2.1 により自動的で、既存の解消証明の冒頭に明記した。
- **可構成性。** [主論文の帰結](../papers/sections/as4-consequences.tex) の有限型表示空間、自己同型の関係保存式、基底変換・右twistの正則写像、Chevalleyの適用を別AI担当と点検した。代数的根・射影座標は補助変数として残し、元の係数上で根を一価に選ばない。一文字Ore終端が使う三次元基底は、Iyudu–Shkarin Theorems 1.6, 1.7 の P1–P8 と T1–T18、既知の解消・potential表示とKoszul双対性によって有限係数族として明記した。未判定のAS述語を係数の定義に再導入しない。対象は $k$ 点と全同型であり、粗モジュライ空間や平坦族を分類するスタックの存在は証明していない。
- **主な一次資料。** RRZ Theorem 7.8/Corollary 0.7 の既知有限位数化とnoetherian等の仮定、Dubois–Violette Theorem 11/§7 の規約、MS Propositions 2.1・Theorems 3.3,5.5、LPWZ Proposition 1.4(c)、三次元のtwist分類、主要四次元構成、Pymの可換点近傍のCY変形、MPS、BILN/BIの対象を照合した。CVの2014訂正を併用する。全文を取得できなかったMS訂正・Zhang1996について、抄録や書誌の確認を全文確認としない。具体的な参照箇所と限界は [CURRENT_COMPARISONS](literature/CURRENT_COMPARISONS.md) に置く。新規性の独立した優先権は主張していない。
- **詳論の入口。** 第一形式と四乗根詳論の相互参照を、共通核・独立な正則種・完全束など個別の局所結果として明記した。入口・重要な接合部は読んだが、全1570証明の意味的依存を独立に再監査したものではない。

### QからFのKoszul補題への局所依存

[QのEX335正則性](proofs/SCALAR_QUARTER_B2S_EX335_POSITIVE_KOSZUL.tex) が使う [Fの二完全束補題](proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex) と、その前提のFrobenius colon補題を点検した。略記していた仮定を、次数一の六元、二つの平方零元の零化イデアル、四つの全次数colon等式として本文に明記した。二平面の次数列と $H_{Ev}(t)=t(1+t)^3$ の導出も加えた。完全対合の条件とKoszulという結論は変えていない。

Qの適合基底 $(u,v,s,t)$ は親二点の行列式 $-2$ によって全生成空間を張る。巡回トップの平坦化階数六から得る有限Frobenius代数に対し、収縮行列の核が四colonと二つの完全対合を与える。適用ゲートは $\delta N\psi\tau(4B-3h^2)\ne0$。$\delta=0$ の二例外直線は $4B-3h^2=0$ でもあるため、平方自由性を仮定するこの適用域の取り落としにはならない。補題は超平面の軌道の有限性を仮定せず、一次生成元数とTor次数の二重帰納を用いる。この経路で元の六関係代数のAS正則性を先に仮定する循環は認めなかった。

次の二検算を、ソースのGit blobを照合した独立コピーから、各120秒・アドレス空間2 GiBの上限で実行し、11.255秒・16.803秒で合格した。Python 3.12.14、SymPy 1.14.0、python-flint 0.9.0を使用。巨大な外部証明書を使わず、元の六対称式から巡回核と256語を再構成する。

```sh
python3 code/verify_scalar_quarter_b2s_ex335_positive_koszul.py
python3 code/verify_scalar_quarter_b2s_ex335_positive_graph.py
```

前者は両標識の四平面核・完全対合・小行列式の零因子を、後者は二親の一致、位相復元、十五境界式、主Pfaffianと二例外を検査する。これは一つのQ→F適用経路の確認である。FがQから使う全域巡回核と独立な正則種の現行の確認は、本書冒頭の範囲による。

### 公表本文・研究ノートと固定証拠

統合定理など七つの証明源で、局所的な帰着を全体の未完状態として述べていた文章を、適用範囲と完成先への案内へ改めた。証明後の案内を新たな証明の前提にしない。四基点→三基点→二基点という分類上の帰着と、同一代数の一回のtwistは区別する。二完全束補題の明示化と、Qplus有限親の `qquad` の誤記訂正を合わせ、直接変更した証明源は九本である。全証明を無変更とした移管時の検査とは区別し、現行digestはこれらの現在のbytesから算出する。

公表時の編集は、`papers/proof_layout.lua` の89規則（56証明源）と、`papers/proof_scope_rules.json` の121規則（113証明源）に分ける。後者は旧進捗文を局所適用範囲に直し、原文と置換後を複数担当が全件読んだ。数式・参照・環境列は不変で、有限例外、未採用計算の実分母、標本不使用、未判定の十分性を保持した。元115候補源のうち意味のある『未分類』二件はそのまま残した。共通エンジンは原文の一意一致、層間の非重複、各規則の一回適用を要求する。`texlua papers/proof_rewrite.lua --check` が合格し、欠落・重複・未適用・層間重複に対する拒否も確認した。

研究ノートは、全358小節・16ラベル・370個の証明パスを保ち、スペクトル、負恒等、四乗根、第一形式の有限・対角・境界へ主題別に再配置した。旧進捗文を除く際、別担当が削除候補と局所留保を照合し、局所化・非零条件・有限例外・失敗した計算・FrobeniusだけからAS十分性を結論しない制約を保持した。本文に証明がある結果は現行証明への参照を入口とする。研究ノート全体の数学的再監査ではない。

CY統合証明の本文変更に伴い、`certificates/finite_unipotent_atlas.json` は元の検証器を独立コピーで再実行して更新した。変更は当証明書の六個の `pinned_inputs` のうちCY本文のSHA-256一つだけである。CY統合証明書と、そこに列挙された174個の依存証明書を取得・ハッシュ照合し、八つのGröbner軌道・四中央化群・正の証拠・誤入力拒否を再計算した。`--write` と再読込検査は1.123秒・1.087秒で合格。173本の生成計算を全て再実行したわけではない。

他研究が固定する旧CY本文を現在の文章で置き換えないよう、`scripts/restore_as4_imports.py` は目録に記録されたGit blobを読取り、サイズとSHA-256の一致を要求する。現行作業木・refs・indexは変更しない。旧blobがなければ従来の固定Release取得へ戻る。旧bytes復元、現行作業木保持、誤digest拒否、blob不在時の代替の四試験と、実際のCY旧本文・固定目録を使う隔離試験が合格した。他研究の固定目録自体は変更していない。

```sh
python3 code/verify_finite_unipotent_atlas.py
python3 scripts/test_restore_as4_imports.py
```

### ソースの移管・計算・組版

`python3 code/verify_paper_series.py --baseline <移管前snapshot>` が合格した。旧主稿の直接proof入力1563件、入れ子を含む1570源について、新六稿への集合・回数・bytesの一致を確認した。欠落・重複は0。既存ラベルの欠落も0。旧inline証明11件中10件は空白とコメントを除き同一で、残る1件は自動有限性の引用だけを加えたことを差分で確認した。この比較は移管時の一度だけ必要で、現行の通常検証は旧資料なしで動く。

現行 `python3 code/verify_paper_series.py` は、1570源の固定digest、全input、label、reference、citationを検査する。これはTeXの静的検査で、数学的証明の検証器ではない。共有文献は各稿自身のbibliographyを用い、外部auxからは数学labelを取り込む。

次の有限検算は、今回いずれも合格した。Python 3.12.14、SymPy 1.14.0、python-flint 0.9.0を使用した。

```sh
python3 code/verify_semisimple_direct342_multigraded_cocycle_descent.py
python3 code/verify_global_classification_atlas.py
python3 code/verify_terminal_family_presentations.py
python3 code/verify_paper_series.py
```

DIRECT342は整数Hermite核から通常対角twistと一般コサイクルの停止集合を再計算し、38 oriented / 64 Galois-stableと一致した。globalは七型と38参照、13終端証明への実際のinput、依存DAG、粗い下降上界、右twistの向き・合成・逆復元を検査した。単一主稿への直接inputという旧前提だけを系列全体の再帰inputへ変更し、数学的検査は保持した。共通表示はOS1/RO3/EB1/FB1の元10テンプレートと144回の円分体上の関係平面比較、四根のDρ、TCの関係保存・外積倍率・中山式への行列代入を確認した。これらの有限計算は全閉値のAS十分性の証明を代替しない。

追加の四検証器 `verify_cy_complete.py`、`verify_cy_zero_commutators_ci22_complete.py`、`verify_scalar_minus_terminal_cover.py`、`verify_scalar_quarter_two_commutators_complete.py` は、本文の分割に対応する読込だけを修正した。CYの173依存（外部support4本を含む）の集合、CI22の31本の順序、負恒等の35参照、四乗根二交換子の15入力が旧構造と一致した。代数・数値計算部分のASTは旧版と一致し、構文・入力整合の確認は合格した。これら四本の数値検証本体は今回実行しておらず、固定証明書も更新していない。

**組版と表示。** LuaHBTeX 1.18.0（TeX Live 2025/dev）で分類六稿を参照が安定するまで連動組版し、主論文18頁、スペクトル261頁、CY391頁、負恒等264頁、四乗根659頁、第一形式880頁となった。方針4頁、研究ノート177頁、非Koszul稿7頁も参照が安定した。全九文書にPDF・SyncTeXを生成し、行幅超過・欠字・未定義参照/引用・重複ラベルは0。技術五稿に残っていた62件の行幅超過と、ノートの目次番号・長いパスのはみ出しを解消した。

主論文の全33,909文字と各文字の座標・外接矩形は全頁画像確認済みの直前版と完全一致した。方針4頁と非Koszul稿7頁は全頁を画像で確認した。ノートは1–20、51、52、54、56、58、62、84、100、102、104、150、170、172、173、174、177頁の計36頁を確認し、2–18頁の目次全体、再編した七主題の入口、長いパスの修正箇所を含む。技術稿で表示化・行分割・見出しを変更した30箇所も画像で確認し、式番号や本文との重なり・端切れはない。長い40個のpath・識別子・SHAはPDFの抽出本文で全文字保持を照合。主論文からの54外部PDFリンクは対象ファイルとnamed destinationが全て存在する。全技術稿の全頁目視・全証明読解とは区別する。

**PDFしおり。** しおりで否定符号やGreek記号が欠ける表示を、common.texの明示的な記号写像で修正した。六稿の全1,738しおりを比較し、変わった72見出しが指定した記号の復元だけであること、元ログから落ちていた91記号と復元数が一致することを照合。否定五件は、原見出しの $z\ne0$、$ut\ne0$、$Z\ne0$、$b\ne s+1$、$q_-\ne0$ に対応する `≠` が実PDFのしおりに全て残ることを確認した（$q_-$ はしおりで `q-` と平坦化される）。本文の全2,473頁・3,893,988文字と各文字の座標・矩形はしおり修正前と完全一致し、方針・ノート・独立稿の全188頁も本文・word座標が一致する。修正後も54外部PDFリンクは有効である。

残るPDF-string警告は数学区切り900、上付き54、下付き66である。区切りの除去はしおりの平文化によるもので、上付き・下付きの区別が平坦化される見出しには明示的な代替表記を付す編集課題が残る。本文の数式、数値、参照には影響しない。警告を一括で隠す設定は用いていない。主論文・方針・ノート・非Koszul稿のPDF-string警告は0。全技術稿の全頁表示・全しおりの人による逐字読解を実施したとはしない。

**確認の限界。** 927登録検証の全件再実行、全終端証明の独立再監査、形式証明、人間の共同研究者の確認・外部査読は行っていない。原稿は未投稿であり、局所的な依存点検と書式の整備を全証明の確認や公表判断に置き換えない。

### 一回のtwist・七型・共通表示を支える確認

中心的twistの合成補題は、旧自己同型群がtwist後も作用することと、次段の中心元が以前の元と可換することから帰納する。群の不変性は仮定せず、固有値の合流後も現在の固有空間を使う。標準単冪解除、DIRECT321/326の固有空間別スカラー、DIRECT327の中山の冪、DIRECT342の通常対角twistがこの条件を満たすことを点検した。任意の終端表示 $(C,H)$ の共役を全同型判定にせず、最終関係六平面を比較する。中央化群公式は標準組 $(B,G)$ にのみ適用する。

七型を指数へ展開すると、重複なし38参照、位数別 $1,4,14,11,8$ となり、四乗はスカラー、十六乗は恒等である。円分共役と反対代数を通常同型とは扱わず、五段上界は74参照までに限る。共通係数表示では、発散零導分の15次元性・階数別帰着、α型の三元商に限る有限階数判定、Clifford型の右twist・Ore拡大、TCの全群とトップの反転倍率 $-1$ を原証明と照合した。三構成だけで全終端を覆うことや、38参照の最小性は主張しない。

以下には現在も有効な個別証明・再現資産の確認範囲と制約を残す。旧74行の確認は、その原カタログに対する確認として読む。

## 左右階数二の融合積による正則性（第472版・2026-12-01）

[スペクトル詳論の定理と系](../papers/as4-spectra.tex)は、共通底から各因子への左右階数二の自由性を仮定する。交互語による短完全列の Ext 制限写像を、二つの先頭文字への分割として計算した。別の AI 担当が係数抽出による余誘導同型・指数のシフト・反対環の議論を点検した。これにより四次元での AS 双対性は各終端のトップの積行列を使わずに従う。元のトップは中山の符号と同型判定に使う。係数式の確認、一般定理の証明、独立査読は別の確認範囲である。

| 終端と旧証明 | 今回の十分性と境界 |
|---|---|
| 共有平方の (SRT1), (SRQ1)。双対側の主イデアル二つ・平面・超平面の colon を全係数で検査 | Ore 因子と、符号 twist で二次双対が可換完全交差になる因子を貼り合わせる。共通底の次数は $1,1,2$。二つの判別はそれぞれ $1$ と $1-\kappa^2$ で、$z$ は自由。一般表示の $q\in kw^2$ では二周期が無限の Tor を与える。(SRQ8) の $\kappa=\pm1$ では $u,w$ も従属するため、元の関係による境界証明を使う。 |
| CY 外積階数二。三表示の因子は反復 Ore 拡大 | 二つの三次元因子と重み付き多項式環への両側基底を用いる。底の次数二の元が融合積全体で中心的であることを仮定しない。 |
| 負中山の一交換子冪零旗・零交換子 Jordan (3,1)。旧証明は三元因子の双対積と Tor を計算 | 両方の三元因子で右 twist 後の対称関係に非零平方がないことを証明した。後者の三・四次の消去は AS 十分性に不要になった。各因子の表示・埋込み、必要条件、群の判定は元の証明を用いる。 |

**再現。** repo ルートから各行を実行する。証明書を生成する旧検証器は別コピーで実行した。

```sh
.venv/bin/python code/verify_rank_two_amalgam.py
.venv/bin/python code/verify_cy_one_commutator_rankfour_projections.py
.venv/bin/python code/verify_cy_one_commutator_shared_ranktwo_square_complete.py
.venv/bin/python code/verify_cy_one_commutator_shared_rankthree_square_complete.py
.venv/bin/python code/verify_cy_ranktwo_regularity.py
.venv/bin/python code/verify_scalar_minus_one_odd_nil_flag_complete.py
.venv/bin/python code/verify_scalar_minus_zero_rank_five_nil_three.py
.venv/bin/python code/verify_frobenius_witness.py --full-tor
.venv/bin/python code/verify_global_classification_atlas.py
make check
```

新検算は三つの三元因子の元の関係を右から変換し、各射影チャートで平方所属の小行列式と開条件の飽和が単位イデアルになることを有理係数で確認した。共有平方二族の行列恒等式も係数環で照合した。上記は全て合格。十六射影の共通入力を元計算から再生成し、固定 SHA-256 と一致した。共有平方の二証明書は固定 JSON と比較して相違が経過秒数のみで、外積階数二の証明書はバイト一致。非 Koszul 例は $\dim_{\mathbb Q}\operatorname{Tor}_{4,5}=2$ と対評価 $-32$ を再現した。新証明にこの反例の排除条件や有限次数の Hilbert 一致を追加仮定としていない。

分類の74参照行、復元・全族間同型の検証器も再実行した。十六射影の表から共有平方二族への台帳上の依存を明示し、C-GLOBAL からの推移閉包は744項目、個別監査 pending は264項目となった。従来の927件の登録は保持し、今回の係数検算は簡素化項目から個別に再現できる。全件の再実行・形式証明・人間による査読は未実施。比較した先行研究は[一次資料の照合](literature/CURRENT_COMPARISONS.md)に記す。

## 証明内見出しの組版互換性（2026-12-01）

利用者提供のMac上の実行ログで、TeX Live 2026（LuaHBTeX 1.24.0、latexmk 4.88）の回帰試験2回と全五文書の組版成功を確認した。方針2回、ノート3回、主稿3回、有限三次稿3回、非Koszul稿2回で参照安定。PDF全頁の表示・行幅超過は未確認。

証明内の段落見出しを common.tex で局所的なrun-in見出しに切替え、固定証明のbytesを保持した。TeX Live 2025/dev（LuaHBTeX 1.18.0、LaTeX2e 2024-11-01 patch 2）で make tex-proof-smoke 相当のlatexmkコマンドが成功し、1頁の表示・参照・QED・証明外のparagraph復元を確認。修正時点では旧エラー全文は未取得だったが、上記の利用者ログで2026の全稿組版を確認した。

再現：`make tex-proof-smoke`。現行九文書は `python3 code/build_pdfs.py` で組版する。利用者提供のTeX Live 2026での成功は今回の編集層追加前の構成に対する確認であり、現行編集層の2026環境での確認とは区別する。詳細は [組版環境](audits/LOCAL_TEX_SETUP.md)。見出しの調整は数学検証の再実行を意味しない。

## 計算資産分離後の再現（2026-12-01）

- D4 の固定 gzip を公開範囲が非公開の Release から選択取得し、元パス・SHA-256 を確認した。
- 元行列と四分割入力を GitHub から取得し、原495 Pfaffian の有理係数を全て再計算した。ローカル Linux の Python 3.12・python-flint 0.9.0 で、元のアドレス空間2 GiB、全体600秒、各段120秒の上限を適用した。
- H 曲線の4添付を空キャッシュから取得し、親の914 pin と二つの hydration 入力の全件、展開した76ソースの SHA-256 を確認した。既存検証器で有理・整数計算も再実行し、10段の消去、10個の全行恒等式、10個の変異入力拒否を再現した。再生成した9個の gzip は OS ヘッダーの1バイトだけが固定版と異なることを照合し、固定版は保った。
- 位数八の無限遠で十四のコロン等式を独立コピーから生成した。証明書の SHA-256 は固定版と一致した。全体定理検証器は74参照行、5段の上界、右 twist と標準単冪復元を再検査した。
- 大容量データのない候補を TeX Live 2021 の LuaLaTeX で組版した。主稿2,514頁、有限三次稿637頁、非Koszul稿7頁、方針5頁、ノート178頁で参照が安定した。Z 周期性の3文書と2検証器、ローカルの C++17/OpenMP/FLINT・日本語 PDF smoke も確認した。TeX Live 2026 では主稿の証明内の段落見出しで組版エラーが出たため、主稿を含む5文書の確認は TeX Live 2021 で行った。

[移管の検査記録](../assets/migration/README.md) に保存範囲と実行上の制約を記す。

## 公表準備の依存監査（2026-11-30）

| 全体定理が必要とする含意 | 証明先と点検範囲 |
|---|---|
| 対象から六関係・線型解消へ | C-14641。[既存の内部監査](audits/AUDIT-001.md)を現行の[解消補題](../papers/as4.tex)と照合。逆順の双対は右の最小解消で、左右の Tor の内部次数が一致する。Euler 多項式の相反性からシフトは4、二段目は左右で次数2以上なので次数2に集中する。定義イデアルの最小両側生成空間に至る箇所も本文に記した。 |
| 半単純基底から有限位数、さらに停止先へ | [direct321](proofs/SEMISIMPLE_DIRECT321_BOUNDED_SPECTRA.tex) の (BS2) は、正の再次数付けの級数を四重極を持つ上下界で挟み、大きな全整数 N で三次以下の Taylor 項を消した上で、完全対合による混合偏微分から得られる。実トップ支持の消去群は二次収縮を保つ。Smith 分解で成分の正確な位数を持つ代表を取り、トーラス内の四乗根で実現する。[direct326](proofs/SEMISIMPLE_DIRECT326_COMPONENT_SPECTRA.tex) では候補支持の拡大により消去群が小さくなり、その単位成分も含まれるので実成分位数は計算した位数を割る。[direct327](proofs/SEMISIMPLE_DIRECT327_TWO_PRIMARY_COMPONENTS.tex) の奇数辺は中山の冪で正確に奇数部分を除く。いずれも逆元が移った関係を保つので (GA1) に戻る。 |
| 74参照の被覆・全閉点の十分性 | [全体定理の表](proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)で向きと終端を照合。位数8の二重平面では最大マッチング数が階数の上界であること、行削除から単項関係が従うことを本文で訂正・証明した。位数16は二つの検証器の選別・関係の再生成まで。負恒等の対称六関係は双対の四二次式が正則列になることと次数5乗法行列の全射性が同値で、二次完全交差の Koszul・Frobenius 性を使う。十二矢の排除は下記。位数別の全行と全閉値での十分性の根拠は本節末の「七十四参照行から証明への対応」にまとめた。 |
| 単冪解除・復元 | [標準解除](proofs/UNIPOTENT_UNTWIST.tex)。関係保存は整数冪から多項式恒等式で全指数に延び、単冪四乗根も保存する。トップへの作用は1。巡回式の四因子の指数を比較すると twist 後の中山は半単純部分と単冪部分の積に戻る。右 twist の符号は原論文 §5.2 と一致する。 |
| 族内外の同型・中央化群 | [(GA3), (GA4)](proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)。可逆な次数一写像が六平面を移すことは二次表示間の同型の必要十分条件。標準解除は同型に自然で、逆向きは四乗根との可換性で積を保つ。従って同じ基底では実自己同型群の中央化群。零点定理の適用先は指定された代数閉体である。 |

十二矢では、三つの階数二の星を使う消去が第四頂点に要求するのはトレース式だけであることを元証明と照合した。二頂点の分岐では、導関数の一致と二本のトレース式の後、階数二の第三頂点の形だけを使う。非例外の階数一では四行の方向の共通零点を開集合上で除き、尺度の平方を消去する。九式の飽和から三つの導関数差の積が零となる。二つの四次ファイバーで原関係から商を作り直し、対応する二つの八次体でともに次数6の次元86（必要値84）を得た。既約体での階数は全埋め込みに移る。

再現は repo ルートで、登録済みの Python 環境と Singular を使う。以下の各行は検証器の実ファイル名で、`.venv/bin/python code/<ファイル名>` として個別に実行する。

```text
verify_semisimple_direct321_bounded_spectra.py
verify_semisimple_direct327_two_primary_components.py
verify_global_classification_atlas.py
verify_unipotent_untwist.py
verify_finite_unipotent_atlas.py
verify_semisimple_eighth_root_binary_plane.py
verify_semisimple_direct323_simple_order16.py
verify_semisimple_direct325_repeated_order16.py
verify_scalar_minus_zero_simple_twelve_two_invertible.py
verify_scalar_minus_zero_simple_twelve_rank_one_required.py
verify_scalar_minus_zero_simple_twelve_complete.py
verify_scalar_minus_zero_simple_twelve_rank_one_conic.py
```

上記12件は今回合格。direct321 は四次支持から表を再生成して固定 JSON と比較し、direct327 は成分表を再生成した上で円分共役を個別に展開し、104と102の共通部分74を照合する。統合検証は向き付き CSV と有限行列例を検査する。各終端での正則性は、元定理の十分性を別に要する。

負恒等の十四 Jordan 型は、異固有値間の Sylvester 作用が可逆で、同一固有値の二ブロック間の自由度が短い方の長さであることから得られる。単一ブロックの反対角一定の解は対称なので、交代部分は零。分割から再生成した全14個の $16\times6$ 行列の階数も一致した。[終端表](proofs/SCALAR_MINUS_TERMINAL_COVER.tex)・[検証](../code/verify_scalar_minus_terminal_cover.py)。交換子次元が5以上の枝は巡回条件の全核を再計算して負恒等を除いた。次元4ではブロック符号で右 twist した六関係は対称で、非零平方が入るには二つの二元二次式束の判別因子が交わる必要がある。互いに素なら交点がなく、Clifford 判定により重根を許す全許容値で正則である。[五次元以上](proofs/SCALAR_LARGE_COMMUTATORS.tex)・[四次元](proofs/SCALAR_MINUS_FOUR_COMMUTATORS.tex)。`verify_scalar_large_commutators.py`、`verify_scalar_minus_four_commutators.py`、`verify_scalar_clifford.py` も合格。

### 第一形式の閉点と再現上の制約

- **H6 の二数体。** [独立検証器](../code/verify_first_I_H6_marker_minors.py)は元の六行八列と15個の商を読み直す。最初の二つを $au^2+bu+c,du^2+eu+f$ と書くと、共通根は $(dc-af)/(ae-db)=N/D$。共通因子を消し、15式の $D^2Q(N/D)$ を二変数環 $\mathbb Q[k,\tau]$ で H6 により割ると全て余り零。上五行に $D$ を掛けて代入し、列 0,1,2,3,4 のうち列1をそれぞれ 5,6,7 に替えた三つの行列式も同じ環で割り切れる。元の五次行列式を $\Delta$ とすると、列1の余因子行が全八列に作用した結果は $\Delta e_1$ である。この式と最終行から核の $m_1=m_0=0$ が従う。
- $\tau=A/B$ を H6 に代入し、分母払いした多項式が各既約定義式で割り切れることを次数56と141で検算。両方で $B,a,ae-db,D,\Delta$ の非零と旧根との相異を素数1019の各証拠点で確認した。消滅には標数零の恒等式、非消滅には各数体の一つの良い還元を使う。よって全197埋め込みに及ぶ。[下流の元座標・旧三核・固定 G6 の検証](../code/verify_first_I_H6_closed_exclusion.py)も両次数で合格。旧展開版は今回56次体まで再生し、600秒で停止した。141次体で旧展開のバイト列を一致確認したとはしない。
- **E の異なる重み同士。** [元の登録コマンド](../code/verify_first_I_E_weight_cross_exclusion.py)は全45組を再計算して固定証明書との照合に合格した（513秒）。既存の格子・同一重みの計算との重複を gcd で除いた後の合計が20,658対、残る必要支持の上界は54,624。Debian bookworm amd64 の FLINT 2.9.0-5 を使用した。この検証から呼ぶ既存ヘルパーがリンクする `/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0` と同じ版のヘッダーが要る。公式 `libflint-dev_2.9.0-5_amd64.deb` の SHA-256 は `134855d68e018fb01e103eca2e43470cda9243744ca176d0210e0f8c02769fa5`、`libflint17_2.9.0-5_amd64.deb` は `114f2ec9184fdfd5de242bb14c5ff134e578ebee1eb5d5f3fcd2acc7405cb107`。後者の共有ライブラリと上記パスの実体を `cmp` で照合し、前者を `dpkg-deb -x` した先の `usr/include` を `CPATH` の先頭に置いた。[配布元](https://deb.debian.org/debian/pool/main/f/flint/)
- **C2/F38。** [正則フレームの検証](../code/verify_first_I_regular_quartic_frame.py)は、C2/F38 の次数94を含む六数体、旧65成分と430対の排除証明書で合格。これは保存した一般の所属恒等式と閉点でのフレームを用いる経路である。巨大な C2/F38 個別係数表については、旧記録にある分割ファイルの SHA-256 照合を越える全再生成を行っていない。
- **上の430対に使う一般所属。** [元の検証器](../code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.py)を、固定564入力を保った別の作業領域で通常実行した。元の二重根曲面の二次式と Pfaffian の係数を再構成し、三次までの65除算、四本の (FR3) の全 $4\times495$ 係数を $\mathbf Q(\kappa,\tau)$ で比較した。係数行列式は $(8,9)$ の法1009で674なので関数体では単元である。(FR1) の四次残差の元494項も零に簡約し、除算は総計3,307段で終了した。1239秒、固定 JSON との差は実行秒数だけだった。これで (FR2) の一般所属と (FR3) の基底変更が確認できる。六つの閉数体での結論には、極を持つ $F_a$ の個別特殊化を使わず、正則な $Z$ の階数433を各数体で証明する枠補題を用いる。[証明 (FR1–4)](proofs/FIRST_I_REGULAR_QUARTIC_FRAME.tex)
- **七位相の二次親。** [元証明 (QJ11)](proofs/FIRST_I_DIAGONAL_GENERAL_QUADRATIC_PARENT_J_QUOTIENT_GLOBAL_SEVEN_SOURCE.tex) の符号は、昇順七添字列に新添字を入れた位置と、外積の収縮公式から従う。[別の検証器](../code/verify_first_I_quadratic_parent_pfaffian_congruence.py)で七つの元係数行列の交代性、共通核の84成分、分母と第10成分が指定開で単元であることを確認した（添字は0始まり）。基底の第10ベクトルをこの核ベクトルで置換するだけで、合同変換後の第10行・列は零、他の主部分行列は元のままである。従って局所化後の八次 Pfaffian イデアルは添字10を含まない165本だけで生成される。生成系の同値は各行の正規化係数の検証と別であり、特に正規化に使う $r^2s+1$ が消える $n=1$ は既存の別枝を要する。旧登録の495行展開は600秒で停止し、生成済み154行の gzip を固定 SHA-256 と個別に照合した。その後、[全495行の独立検証器](../code/verify_first_I_quadratic_parent_pfaffian_rows.py)で、七つの位相を変数に保った九変数整数多項式として各八次主 Pfaffian を直接計算した。元行列を4倍したことによる $4^4$、元の対角合同因子、添字10を含む330行の $E_0$ と正規化の七因子を戻し、495行すべてで全係数が一致した。入力は [四分割マニフェスト](../research_inputs/first_I_diagonal_general_quadratic_parent_rs_verified495_Pf_rows.json.gz.parts.json)で、結合 gzip は66,491,819 bytes、SHA-256 は `865eaf3e4cd38f9460e17ef7a51d1389f957327774850a054984c4f14fe9bb10`。行ごとの照合には固定源の SHA-256 を使う。元の登録済み [全閉三一次式の検証](../code/verify_first_I_diagonal_general_quadratic_parent_original_threeL_all_closed.py)も約192秒で合格し、$t^2=2,25/6$ の二数体で元位相・$r$ の全係数と二つの体成分の正の所属恒等式を再現した。
- **一般親の階数開。** [原稿の (GP7)–(GP9)](proofs/FIRST_I_DIAGONAL_GENERAL_PARENT_RANK_OPEN_GHOST.tex)は九次小行列と各内容を可逆にした上で随伴行列恒等式を使う。二次式イデアルが $z_2^2$ 以外の全二次単項式で生成されるなら、その Proj は $D_+(z_2)$ 内にあり、そこで $z_0=z_1=z_3=0$ の被約切断となる。元の親・四位相核・共通切断・その階数上界を再計算した。旧展開の子計算は120秒の段階上限で停止した。[独立検証器](../code/verify_first_I_parent_shifted_quadrics.py)は元の十二位相の再構成行列に四列を入れ、(GP6) の基底変換後に列ごとの共通因子を先に取り出す。元15式を対角・交差成分に偏極すると、消える平方を含む全150係数が、すべての行・列の内容を戻した (GP7) と一致する。元の六行六列交代行列では四つの位相ごとに共通因子を取り、三対の完全マッチングで Pfaffian を展開した。全20係数のうち四項だけが残り、すべて $\phi_0^2$ を含む。いずれも五変数の標数零恒等式である。一般点、L、M の両符号の四有理点については、元の分母とピボットの非消滅を素数1009で検査し、九次小行列式は順に104、560、339、964となった。これで明記した開での被約切断と主 Pfaffian 可逆部分の排除を確認した。境界には各々の閉点証明が要る。

### 位数16の表示からの十分性

[単純固有値の (OS1)](proofs/SEMISIMPLE_DIRECT323_SIMPLE_ORDER16.tex) では、双対の三二次式により $BC=0$ の両場合とも $B=C=D=0$ となる。三式の高さは三で、可換多項式環内の正則列をなす。二次完全交差の Koszul・Frobenius 性から三次元の基底を得る。右 twist で $1\otimes H^{-1}$ を実際に代入し、最後の対角自己同型が三関係を保つことを確認した。[重根の場合](proofs/SEMISIMPLE_DIRECT325_REPEATED_ORDER16.tex)の (RO2) では $\partial(ac-z^5ca)$ の係数は $z^{-2}+z^6=0$、$\partial(ad-z^{10}P^{-1}da)$ は $ac^2=z^{10}c^2a$ と $z^2+z^{10}=0$ で消え、$\partial(cd+zdc)=c^3-c^3=0$。これは任意の $P\ne0$ で成立する。(RO3) は同じ三次元基底の二生成元を交換して斜変数を加える。(RO4) では $b+ic,b-ic$ が反交換する二次元量子平面から出発し、$d$ による斜拡大後に $d^2c=z^6cd^2$ を使うと $\partial(b^2+c^2)=0$、他の二式でも零になる。以上は高階数部の全許容係数と両単純参照の正則性を与える。低階数部で用いる [一文字の Ore 定理](proofs/SEMISIMPLE_DIRECT324_SINGLE_LETTER_ORE.tex) は、逆向きに実四次トップから混合関係を回収し、順向きには三次元正則基底とトップ指標を仮定する。位数16の低階数で参照する CY 基底の全枝の十分性は別の監査項目である。

### CY 基底の二つの境界

- **三交換子・一次低下の二族。** [有限認識定理](proofs/CY_RANKTHREE_LINEAR_FIBER_FINITE_CLASSIFICATION.tex)の七係数では、$\Delta\ne0$ と次数3・4・5の全階数を併用する。四次テンソルの両側平坦化階数 $4,6,4$ が双対 $E$ の完全対合を与え、$E_5=0$ なら次数一生成性によって後続次数も零となる。中心二次式による二段の商 $D\to E$ で、仮に逐次零化イデアルが非零なら、$H_E-(1-t^2)^2H_D$ の最初の非零係数は正となる。実際には級数が等しいので二式は正則列である。[随伴次数付き代数の同定](proofs/CY_RANKTHREE_LINEAR_RANKDROP_KOSZUL.tex)には既知の全 Hilbert 級数を使い、重み付き bar 複体は各内部次数で有限である。[二低下点型](proofs/CY_RANKTHREE_TWO_DROP_KOSZUL.tex)の右イデアル23行は二次包含と全次数の次元式で colon と一致する。これで $D$ の Koszul 性が $E$ に降下する。対応する三つの登録検証器を再実行し、特殊値 $\eta=0$ を含む一様な小行列式と20個の有理検算例を確認した。
- **零交換子・$CI(2,2)$ の四単点。** [統合定理](proofs/CY_ZERO_COMMUTATORS_CI22_COMPLETE.tex)の12本の有向辺の全4,096支持は218置換軌道に分かれる。24置換と整数格子による同型判定を再生成した。周辺族 $T$ と全共有族 $P$ は[右イデアルによる Koszul 判定](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ADJACENT_SHARED_ALL_REGULAR.tex)と[全係数の証明](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_FULL_SHARED_ALL_REGULAR.tex)を照合。$P$ では最初に巡回四次テンソルの零化イデアルを用いて Frobenius 代数を得る。$4,6,4$ の平坦化だけで二次性を仮定せず、許容域での小行列式の単元性と線型な右イデアルの filtration から Koszul 性、従って二次性が出る。$T$ の $\lambda\ne0,-1,-2$ と $P$ の全許容係数について両登録検証が合格。他の射影型の排除・十分性と統合証明書の31直接依存の再生成結果は、下の重複基点・四単点の項に記した。
- 二つの旧登録検証が移動前の原稿パスに依存していた。$CI(2,2)$ の検証が読む証明書31件は、主稿内の定理区間と従前の固定証明書の順序・全パスが一致することを確認。スカラー $\pm i$ の二交換子層では、主稿への15証明の取込みと、研究ノートから同じ15証明源への個別リンクを検査する。既存コマンドと数学的な検査は保持した。

### 零交換子の重複基点と四単点の共有係数零層

- **射影系の被覆。** 像の次数と一般次数の積の上界、退化チャートの全分岐、非退化チャートの二次関係から二次曲面束に帰着する過程を照合した。直線基点型は自由商または実関係の平方で排除され、二重被覆型では二族が残る。残る基点は滑らかな円錐曲線上の長さ4の因子である。座標変換が全て見えていることを示すため、$B=H^0(\mathcal O_Z)$ の乗法核の安定化群を $B^\times\rtimes\mathrm{Aut}_{k\text{-alg}}B$ として証明した。同じ長さの点だけを交換できる。実関係を保存する条件は各型で別に課す。[射影系の定理](proofs/CY_ZERO_COMMUTATORS_QUADRIC_PENCIL_PROJECTIONS.tex)
- **局所長 $4,31,22$。** $4$ 型では二対象が残り、第三候補は次数4の次元37（必要値35）。$31$ の一対象では双対の三対合行列式が $1/16,-1/256,1/16$ で、右イデアルの colon も閉じる。$22$ では三個別代表と三族が残る。(TT14) で $t+2$ が消えると $h$ は剪断で消えない。(TT3) の六関係の先頭語は特殊値に依らず単元小行列を持ち、四通りの重なりを $\mathbb Q[h]$ 上で解消した。これにより $\mathcal F_h$ の全 $h$ で PBW 基底があり、三段の Ore 拡大から AS 正則性が従う。既存の双対による証明も保った。[境界の六関係と証明](proofs/CY_ZERO_COMMUTATORS_CURVILINEAR_TWO_TWO_COMPLETE.tex)
- **局所長 $211$。** $x_0\ne0$ と $x_0=0, x_{15}\ne0$ はそれぞれの正規形と許容域を照合した。両方零の最後の層では、二つの上三角族が $\mathbb Q(i)(h)$ 上でともに次数6まで必要次元、次数7で123（必要値120）を与える。特殊化で元の関係行列の階数は増えない。許容域での分母と共役の符号を確認し、各閉点でも排除できる。[次数7の排除](proofs/CY_ZERO_COMMUTATORS_DOUBLE_SIMPLE_FINAL_EXCLUSION.tex)
- **四単点の共有係数零層。** 六つの対角係数の相補積が全て非零なら (FS8) の関係は Smith–Stafford の六関係に移る。三つの禁止直線は順に $\lambda=-1$、$1=-1$、$\lambda=0$ を要求する。定理0.3の全結論と主稿の解消補題から許容域全体が Koszul。相補積が消える場合を含め、(FZ7)–(FZ9) から $\mathcal Q,\mathcal O,\mathcal H^0,\mathcal H^1$ の四型へ進む。量子型の係数の消失は全729パターンの閉路または双対の退化で判定。$\mathcal O$ の除外四曲線はいずれも次数3の次元が一般点で21となり、交点 $\lambda=-1/2$ でも下がらない。残る点の右 colon と双対対合は (FZ11)–(FZ12) で、反転する因子は許容条件に限られる。[四単点の対角開集合](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_DIAGONAL_OPEN_COMPLETE.tex)・[境界](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_SHARED_ZERO_COMPLETE.tex)

- **四単点の出次数一。** $x_0=0$ の第一共有係数層では二つの独立な対角重みによる四分岐の後、八つの境界表示を元の次数3の関係行列（商の次元21または22）で排除する。(FN7) の四段の右 Koszul flag と三対合では $\lambda,\lambda+1,4c\pm1$ だけを反転する。$x_0x_1x_5\ne0$ で $p\ne1$ の第二開部分では、(FO5) の二式により $q\ne0$ なら $u=v=0$、残る飽和が単位イデアルとなる。$q=0$ の全解の (FO6) の右 colon は同じ族内に閉じ、三対合行列式は $-1/16,-\lambda^2/16,-1/16$。$p=0$ では $(bc)$ に続く対角変換により $H_{\lambda,0}\simeq F^1_{1/\lambda}\simeq F^1_\lambda$ と重なる。[第一共有係数層](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_FIRST_SHARED_COMPLETE.tex)・[第二開部分](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_SECOND_SHARED_OPEN_COMPLETE.tex)

再現は repo ルートで下記の各名を `.venv/bin/python code/verify_cy_zero_commutators_<名>.py` に渡す。16本を再実行した。

```text
image_reduction                         nondegenerate_chart
degenerate_chart_second_quadric         quadric_pencil_projections
line_base_exclusion                     double_cover_complete
curvilinear_four_complete               curvilinear_three_one_complete
curvilinear_two_two_complete            double_simple_nonzero_complete
double_simple_second_complete           double_simple_final_exclusion
four_simple_diagonal_open_complete      four_simple_shared_zero_complete
four_simple_first_shared_complete       four_simple_second_shared_open_complete
```

追加の `.venv/bin/python code/verify_cy_two_two_boundary_pbw.py` は (TT3) の全16行6列から出発し、六関係、定数の先頭小行列式、二通りの簡約と本文の四正規形を照合する。入力は追跡済みのテンソル構成だけである。同じホスト上の空の作業ディレクトリと新規 Python 3.12.14 仮想環境にも必要なローカルモジュール22本だけを置き、`requirements.txt`（SymPy 1.14.0、python-flint 0.9.0）を新規インストールして再実行した。既存の証明書・ビルド出力を置かずに合格した。

### 四単点の行列式境界、十二辺支持と一交換子への接続

- **出次数一の全境界。** $x_5\ne0$ で $x_0x_2=x_1^2$ のとき、元の残余式から $x_9(16x_9-\lambda^2+1)=0$。$x_9=0$ 側の局所化イデアルは (FG5) と一致し、$\lambda=1,\pm i$ が残る。$J^\eta_0$ の次数5は58、$h\ne0$ では右 colon の循環と完全対合が $\mathbb Q(i)[h,h^{-1}]$ 上で成り立つ。一般の $R^\eta_\lambda$ では (FG6) の $aa,ab,ac,ad,bc,bd$ 行が単位行列となる。旧本文の「六次元空間 $(A_0)_2$」を訂正した。六次元なのは関係空間で、その商と直交補はいずれも十次元である。$t=0$ の双対の十関係は階数10、元の六関係との全60対合が零。正規二次列の Hilbert 級数恒等式 (FG8) の誤差は零化加群の非負係数和である。固定次数の bar 複体から得る一般点の下界と PBW 商の上界が全許容点で一致し、双対側でも正則二次列を得る。[一般境界](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_GENERAL_BOUNDARY_COMPLETE.tex)・[純虚境界](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_IMAGINARY_BOUNDARY_COMPLETE.tex)
- **第五対角係数が零。** 開部分では $pq\ne0$ の二つの飽和枝が $(\lambda,p)=(1/2,-2),(2,-2)$ となり、それぞれの二符号が同じ $N$ に移る。$q=0$ 側の $M$ の右 colon と三対合は $p-1$ のみの局所化で有効。境界では (FB7) の零点だけを一般値から切り離す。$\lambda^4=-1,\lambda^2=-1$ の非零結合係数は次数5が59,58、$\lambda=-1/2,-2$ では次数3が21になる。$r\ne0$ の生存族は $R^\pm_1$ に明示的に同型、$r=0$ の $C$ の対合行列式は $256i,-65536,256i$ である。[開部分](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ZERO_FIFTH_OPEN_COMPLETE.tex)・[全例外](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ZERO_FIFTH_BOUNDARY_COMPLETE.tex)
- **出次数二。** $x_0=0$ または $x_5=0$ の角で残る $J$ は置換と対角行列で元の全係数が一致する。二つの $L$ は共有支持数6で他の候補と区別され、その右イデアルの族は次数5で尽きる。$x_0x_5\ne0$ の開部分は元の全語関係行列の次数3が一般点で21なので全値で排除できる。閉境界では $S$ の次数4が37で、$T^\eta_{-2}$ はこの $S$ に一致する。$T$ の他の許容値では二次双対の有限性に加え、二つの階数二形式の非零小行列式 $\pm8$ により三次元生成空間の右 colon が閉じる。これが全許容点の Koszul 性を与える。[閉境界](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ADJACENT_SHARED_BOUNDARY_REDUCTION.tex)・[全点の十分性](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ADJACENT_SHARED_ALL_REGULAR.tex)
- **出次数が0または3。** 混在する14支持は、活性頂点の数が1,2,3の三場合で元の $D=0$ と矛盾する。十二辺の可逆主ブロックの枝では (FT6) が残るブロックを一意に定める。(FT10) の分母 $d$ が消えると $4\lambda^2(\lambda+1)^2=0$ が必要となる。(FT12) の二根から $P$ の二符号を復元する。実関係と双対の同定および全許容点の右 colon は別の十分性定理で照合した。全主ブロックが特異なら、階数一を含む場合と全て階数二の場合に分ける。前者の生存候補は明示的な $r=1$ 境界に移り、次数5が58以上となる。後者は非零の主二次小行列を選べる。全下側ブロックを戻した最後の三差は $\lambda=1,-2,-1/2$ の三値だけを残し、そこでの最大公約数はそれぞれ $8g-1,8g+1,g$ でいずれも非根条件と矛盾する。[可逆主ブロック](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_FULL_SHARED_INVERTIBLE_REDUCTION.tex)・[階数一](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_SINGULAR_RANK_ONE_EXCLUDED.tex)・[階数二](proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_SINGULAR_RANK_TWO_EXCLUDED.tex)
- **一交換子の入口。** $\ker SS$ の $B^{\mathsf T}$ による像が実交換子に単射するため、対称階数は4または5。階数4の Segre 関係の二平面の交わりにより、非共有5型と共有11型に分かれる。階数5の関係を含む鉛筆に二本目があると唯一の退化点が階数3で、末尾二次ブロックの階数0,1はともに禁止された階数4関係を強制する。唯一の関係が定める滑らかな三次元二次超曲面上で、像が曲面なら素因子分解と Bézout により独立な第二の二次関係を生じる。優越な場合は (RFC5)–(RFC10) の二次シジジーと行列式1の基底変換で円錐曲線基点型に帰着する。Schur 補の階数1と非零等方ベクトルからは $\gamma^2=0,1/4=0$、零ベクトルからは実平方を得る。平方があれば $[d|\cdots|d]$ は任意の長さで bar サイクルであり、同じ内部次数に境界の原像がない。この点は主稿の関係の道の補題に追記した。16射影それぞれの持ち上げの十分性は別の工程である。[五二次式の定理](proofs/FIVE_QUADRICS_RANKFIVE_CONIC_CLASSIFICATION.tex)・[Schur 補による排除](proofs/CY_ONE_COMMUTATOR_CONIC_BASE_EXCLUSION.tex)・[関係の道](proofs/RELATION_PATH_OBSTRUCTION.tex)

- **一交換子の共有射影の三例。** $q=d^2$ の実交換子の三軌道は、平方や二周期の関係、または元の関係行列の次元障害で排除される。例えば (SSE8) の次数4の商は $256-215=41>35$、(SSE9) の次数3の商は $64-43=21>20$ である。$q=b^2$ と $q=b^2+c^2$ はそれぞれ一つの正則同型類を残す。後者の外部位置では $\kappa^2=1$ を別に戻し、実対角変換で両符号を照合する。両代表の正則性は表示 (SOS1)、(TWS1) からも読める。各段の新変数を $b,c,d$ の順に加えると、(SOS1) の $c$ の段だけ $\sigma(b)=b+a/4,\sigma(a)=a$、その他は恒等である。(TWS1) では三段とも恒等。既証の PBW 基底と結合律により残項は斜導分で、いずれも可逆な $\sigma$ による反復 Ore 拡大となる。CY 性は各証明の完全対合と反巡回トップで確認する。[独立平方の排除](proofs/CY_ONE_COMMUTATOR_SHARED_SQUARE_EXCLUSION.tex)・[一平方](proofs/CY_ONE_COMMUTATOR_SHARED_ONE_SQUARE_COMPLETE.tex)・[二平方](proofs/CY_ONE_COMMUTATOR_SHARED_TWO_SQUARES_COMPLETE.tex)

- **一交換子の非共有射影の二例。** $q=a^2$ の二枝は実交換子の $\bigwedge^2 L_2$ 成分の零・非零で区別される。横断枝では (T2) が $\gamma=1/8$ を強制し、全候補で一次平坦化の小行列式は $1/64$。内部枝は $\gamma=0$ で二生成元の自由商になり、残る枝の四重なりの分母 $1\pm4h$ は排除済みの境界でのみ消える。$q=ab$ の内部・等方・非等方の三枝では、境界を元の六関係に戻した。等方枝では関係の小行列式が $-k$ で、全自由係数への特殊化で基底を保ち、次数3の次元が22または21、残りは次数4が37で排除される。非等方枝では $C_r$ の $r^2=-1$ を含め自己同型群の増大を照合した。[平方追加の統合](proofs/CY_ONE_COMMUTATOR_SEGRE_SQUARE_INTERNAL.tex)・[二直線追加の統合](proofs/CY_ONE_COMMUTATOR_SEGRE_SPLIT_NONISOTROPIC.tex)

- **非共有の追加式 $a^2+c^2$ の有限チャート。** $p=Av-2$, $t=8v\ne0$ とすると許容条件は $F_-F_+\ne0$、$F_\pm=p(t\pm1)^2+2$。係数環では $t\pm1$ を反転せず、二つの Bézout 行結合で単元ピボットが取れる。13個の右イデアルの colon と三対合 $1/256,-1/65536,1/256$ が $t=\pm1$ を含め成立する。$F_-=0$ は次数4の商が一般点で37、$F_+=0$ は $t\mapsto-t$ により同じ排除になる。元の `verify_cy_one_commutator_two_squares_finite_regular.py` を再実行して全てを照合した。この結論の前提となる候補チャートの被覆および別チャートの検算は継続する。[有限チャートの定理](proofs/CY_ONE_COMMUTATOR_TWO_SQUARES_FINITE_REGULAR.tex)

最後の階数二の消去は Gröbner 基底とも独立に照合した。第1・第2の CY 多項式の $g$ に関する整数終結式は次数124で、$\lambda^{45}(\lambda+1)^{59}(\lambda-1)^{10}(\lambda+2)^5(2\lambda+1)^5$ の非零定数倍になる。許容される三点では第3式を戻して上記の最大公約因子を取る。短い追試は `.venv/bin/python code/verify_cy_rank_two_terminal_resultant.py`。入力は `certificates/cy_zero_commutators_four_simple_singular_rank_two_excluded_certificate.json`（311,136 bytes、SHA-256 `b5d92a0fc4f84a71f176bb66d7172a28c72b52d032aafa507dfc7704fd98b57d`）の三差である。この1ファイルと検証器を新規仮想環境へコピーして合格した。元の Schur 式から三差を導く段階は従来の全検証器が担当する。

零交換子の統合証明書 `certificates/cy_zero_commutators_ci22_complete_certificate.json` の `dependency_certificates` に挙げる31件について、それぞれ対応する `code/verify_<証明書名から末尾の_certificateを除いた名>.py` を再実行した。31件すべてが合格し、再生成した31ファイルの SHA-256 はすべて統合証明書の登録値と一致した。統合検証・零交換子全体・全体定理の索引検証も合格した。

一交換子の入口の個別追試は `verify_cy_commutator_symmetric_rank_bound.py`、`verify_cy_one_commutator_rankfour_projections.py`、`verify_five_quadrics_rankfive_unique.py`、`verify_five_quadrics_rankfive_conic_classification.py`、`verify_cy_one_commutator_conic_base_exclusion.py`、`verify_relation_path_obstruction.py` の6本で、いずれも `.venv/bin/python code/<名>` で合格した。

一交換子の五つの射影の追試は `verify_cy_one_commutator_<名>.py` の `shared_square_exclusion`、`shared_one_square_complete`、`shared_two_squares_complete`、`segre_square_transverse`、`segre_square_internal`、`segre_split_internal`、`segre_split_isotropic`、`segre_split_nonisotropic` の8本。共有型3本は再生成した JSON の経過秒数だけが異なり、その他の全フィールドの一致を確認して正本の証明書を保持した。

### 一交換子の非共有二平方と共有十一型

- **非共有 $a^2+c^2$ の被覆。** 外側だけなら $T^*T=\delta I$、$\delta\ne0$ と $T-T^*$ の冪零性により、一般固有空間は互いに直交する二次元空間に分かれる。二次元直交群には非自明な単冪元がなく、実交換子の外側二係数の同時非零が排除される。残る九標準型（三連続族と六つの孤立型）は重み付きの場合も含め四つの PBW 重なりが解消し、一次平坦化の固定小行列式が $1/64$。交差開部分の六方程式 (O2) では $A\ne0$ を解き、$A=0$ で $B=0,2$ を個別に戻して二チャートを尽くした。無限遠の $128e=\pm1$ では次数4は37、他の全点では三対合と12 colon を確認した。$z=0$ の三位置は元の関係行列の九つの一様階数上界で排除する。$z\ne0,st=0$ の最後の曲線は、有理関数体上で $\dim A_5=57$、元の $1536\times1024$ 多項式行列の階数は全点で967以下となり、必要な56に反する。外側九型・有限・無限遠の同型関係は支持と規格化後の群作用で分離される。[全射影の系](proofs/CY_ONE_COMMUTATOR_TWO_SQUARES_FINITE_REGULAR.tex)
- **共有平方 $d^2+b^2$, $d^2+b^2+c^2$。** 双対の有限 Frobenius 代数で $J=ka+kd$、$H=J+kb$ と取る。$JE$ の次数2の欠損は $(bc+cb)/2$ の一座標だけで、$b$ 行が消す一次空間は $H$。$JE$ の次数3以上と $HE$ の次数2以上は全空間なので $(JE:b)=HE$、$(HE:c)=E_+$。既証の $a,d$ の相互零化子と $(dE:a)=JE$ と合わせ、両型で共通に六イデアルだけで Koszul 性が従う。後者の $d$ の左右積の小行列式は $4(1-\kappa^2)$。$\kappa=\pm1$ は二周期、$\kappa=0$ は別の Schur 計算、$\kappa^2=-1,z=0,\ell=-m$ の位数8の自己同型も含めて確認した。[階数二平方](proofs/CY_ONE_COMMUTATOR_SHARED_RANKTWO_SQUARE_COMPLETE.tex)・[階数三平方](proofs/CY_ONE_COMMUTATOR_SHARED_RANKTHREE_SQUARE_COMPLETE.tex)
- **共有 $ad,ad+b^2,ad+b^2+c^2$。** $aV+kbc$ を $dV+kab$ に変数置換した二直線型では、二生成元自由代数への全射または実平方で余分な軌道が排除され、二つの正則代表の全三対合と重なりが成立する。二つの放物型では $C(t,u,v)$ の PBW ピボットは $256t^3(t-1)^3/(t+1)^3$。$t=1/3,3$ を失わず、二平方の $t=3$ における不変量 $v+u^2/16$ も実変換で確認できる。非零交換子比は二平方では $\kappa^2=1$ に限られ、そこでは元の六関係の線型結合が $a^2$ となる。[二直線](proofs/CY_ONE_COMMUTATOR_SPLIT_CONIC.tex)・[放物型二平方](proofs/CY_ONE_COMMUTATOR_SHARED_PARABOLIC_TWO_SQUARES_COMPLETE.tex)
- **共有 $bd,bd+c^2,(b+c)d$。** 第一の正則族は分母を持たず、$\lambda$ と $-\lambda$ が同型。第二の正則族では PBW 規則の全分母は $h$ の冪であり、$h=-1/4$ も含む。加えた $c^2$ によって実関係が変わる枝を元行列で再計算した。第二・第三の各三つの候補チャートでは次数5の一般次元が57,60,60となり、全ての特殊化で必要な56を超える。第三の残る軌道は矛盾、$\ell d=d\ell=0$ の二周期、または次数3の下界22で尽きる。[接線型](proofs/CY_ONE_COMMUTATOR_SHARED_TANGENT_SQUARE_COMPLETE.tex)・[積の排除](proofs/CY_ONE_COMMUTATOR_SHARED_SUM_PRODUCT_EXCLUSION.tex)

上記の追加追試は `.venv/bin/python code/verify_cy_one_commutator_<名>.py` で行った。非共有の6本は `segre_two_squares_external` と `two_squares_` に続く `cross_open`, `cross_boundary`, `zero_corner`, `boundary_exclusion`, `infinity_regular`。共有の8本は `split_conic`, `shared_ranktwo_square_complete`, `shared_rankthree_square_complete`, `shared_parabolic_square_complete`, `shared_parabolic_two_squares_complete`, `shared_tangent_product_complete`, `shared_tangent_square_complete`, `shared_sum_product_exclusion`。既に点検した共有3型と非共有2型を合わせて、16型のうち14型にあたる。非共有の残り二型 $a^2+cd,ab+cd$ の正則性・境界・同型は次の二節に記す。

### 非共有の平方・分裂型と二重分裂型

- **平方・分裂型 $a^2+cd$。** 外側の横断・非等方・等方の三位置を区別した。非等方の (SN5) では $cX=MXc$、$dX=M^{-1}Xd$ であり、二段目の斜導分を関係 $cX-MXc$ に作用させると可換な $a^2$ と $X$ の交換子になる。$\det M=(\kappa+s)/(\kappa-s)$ の零・極は元の関係に戻して排除する。等方の $s=\pm1/4$ は次数5で初めて排除される三枝の次元が61,57,57。上行交差の虚数二点を含む排除は (CZ4) の二因子の積が $1/16$ となる既約多様体上の階数上界である。下行片成分の $w=-16,-32$ は別の右イデアル族を持ち、$w=0$ の次数7は121。最終枝の (LO6) の通常同型を二度適用すると恒等である。直接代入で $D'_0=D_0/(kw)$、$F'_\pm/F_\pm=-(4s\mp1)^2/(4s\pm1)^2$ となるので、$F_-F_+$ は不変。$W_+=0$ を $W_-=0$ に移す (LO11) は反対代数で、全同型には加えない。[外側の共鳴](proofs/CY_ONE_COMMUTATOR_SQUARE_SPLIT_ISOTROPIC.tex)・[片成分の例外切片](proofs/CY_ONE_COMMUTATOR_SQUARE_SPLIT_LOWER_SINGLE.tex)・[最終枝と軌道](proofs/CY_ONE_COMMUTATOR_SQUARE_SPLIT_LOWER_OPEN.tex)
- **二重分裂型 $ab+cd$ の四交差・外側両非零・非分解可能層。** 一般帰着で $s+t\ne0$ を実変換で確保する。体積 $\gamma\ne1/8$ では (FVR2) の全分母が先に非零と分かり、元十五式の三線型結合から矛盾 $2\rho^2\gamma=0$ が得られる。体積 $1/8$ の場合に使う二組の消去は $\rho=1/3$ を元の式で別計算する。対称候補の $r=2$ も同じ直線に戻る。$W$ の全値における三次小行列の非消失、四つの平面の次数2の階数5、(FNR9) の双形式の左右核を確認した。$H_0=J_0+kb,H_2=J_2+kb$ と取ると、$b$ の行と列の核がそれぞれ $H_2,H_0$ である。二超平面の colon が相手の生成するイデアルに戻るため、十四個の右イデアルで全 $r\ne0,1$、全 $W$ の Koszul 性が従う。八つの正規化変換のうち同じ表示に戻るのは恒等と $W\mapsto 2-W$。安定化群が増えるのは $W=1$。この行の点検で二重分裂射影の他の八区分の十分性までは判定しない。[体積の必要性](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_VOLUME_REDUCTION.tex)・[非分解可能層の十分性](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_NONDECOMPOSABLE_REGULAR.tex)

- **二重分裂型の交差なし・一交差・隣接二交差。** 外側二成分がともに非零なら $\gamma st=0$ であり、可逆な $T$ と $T-T^*$ の可換性から $t=\pm s$ が必要。規格化後は $s^2=-1/16$、二符号は同型で、三対合 $i/4,-1/16,i/4$ を持つ一孤立類が残る。一方のみ非零の等方枝では $s=\pm1/4$ の次数5の下界60,57で両共鳴値を排除する。非等方枝では可逆な行列とその逆による二段の Ore 表示になり、$\kappa=\pm s$ は次数3の下界21で排除する。一交差で生き残る (DC4) の孤立類の三対合は $-i,-1,-i$、$\gamma=1/8$ の両符号の曲面は次数4が37以上。隣接二交差の (DA8) は $h=0,-\epsilon/4$ も含まれ、実際の変換 (DA9) を用いて符号を固定する。$pz\ne0$ で11イデアルの colon が閉じ、$z=0$ は次数3、$p=0$ は次数7の下界121で排除する。[外側の分類](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_ISOTROPIC.tex)・[一交差](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_CROSS_SINGLE.tex)・[隣接二交差](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_CROSS_ADJACENT.tex)

交差なし・一交差・隣接二交差の五つの元検証器 `code/verify_cy_one_commutator_double_split_<名>.py`（`external_both`, `isotropic`, `nonisotropic`, `cross_single`, `cross_adjacent`）は全て合格した。

平方・分裂型の元検証器は `code/verify_cy_one_commutator_square_split_<名>.py`。外側 `transverse`, `isotropic`, `nonisotropic` と交差 `cross_zero`, `cross_top`, `lower_zero`, `lower_open_zero` および `lower_single`, `lower_open` の全9本が完走した。最終枝では元の方程式の131本の Gröbner 基底と全許容域の右イデアルを再生し、二つの七次障害を含む境界の下界を確認した。これで非共有四型と共有十一型の計15型を点検した。

四交差・両外側・非分解可能の枝で再実行した6本は `code/verify_cy_one_commutator_double_split_full_<名>.py` の `both_orbits`, `general_reduction`, `symmetric_candidates`, `nondecomposable_eighth`, `volume_reduction`, `nondecomposable_regular` で、全て合格した。

### 二重分裂型の対角・三交差・四交差の残り

- **対角二交差。** 体積零で実際の交換子が分解可能な場合、(DR1) の階数一表示と (DR2) の二因子の積による開部分を用いる。階数上界は既約なパラメータ空間上の多項式小行列式の消滅から各閉点へ移る。体積非零では元の Schur 方程式から $\gamma=1/8,1/12$ を得る。後者の四点は実生成元変換で一軌道になる。前者の二チャートは $Q-R\ne0$ で全域を覆う。分解可能な枝では (EB8) から $c,a-b,d,kz\,a-qb$ の順に補直線を取り、四つの colon が一周する。四超平面を含む計十四イデアルで全許容点の Koszul 性が従う。非分解な枝では対合の固定点 $z=-i/512$ を含め、欠損するチャートは PBW 表示と実同型で検査した。対角全体では三族と三孤立類を得る。[対角の体積](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_DIAGONAL_VOLUME_REDUCTION.tex)・[四つの補直線](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_EIGHTH_DECOMPOSABLE.tex)・[対角の非分解型](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_EIGHTH_NONISOTROPIC.tex)
- **三交差。** 二つの非零成分を正規化した後に積 $vw$ を保持し、元の Schur 方程式で体積は $1/8$ に限られる。非分解型では $t/s=-1$、$s^2=-1/64$ となり、PBW と Frobenius 対合が残りの全係数で成立する。分解可能型の除外には次数4、5、7の次元下界37、57、121を枝ごとに適用する。反対代数を使う境界の排除は Hilbert 関数の一致によるもので、通常同型の同一視には使わない。[三交差の体積](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_TRIPLE_VOLUME_REDUCTION.tex)・[非分解型](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_TRIPLE_EIGHTH_NONISOTROPIC.tex)・[分解可能型](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_TRIPLE_DECOMPOSABLE.tex)
- **四交差の外側零・片外側。** 外側零の欠損双形式 (FZ7) の非零ブロックは行列式 $\pm4\delta$ の二行二列である。二次元の核を持つのは零ブロックを戻した四行四列の形式であることを、(FR9) とともに本文で明記した。(FZ7) の行の和 $(2,2)$ と差 $(-2\delta,2\delta)$ が $\langle c+d\rangle,\langle a-b\rangle$ を交換するため、$y\ne z$ で十二イデアルが使える。片外側では (FR1) の各因子が非零な局所環で Frobenius 対合と colon が成立し、$q=0$ は七次の下界121、$16tq+1=0$ は通常同型 (FR2) でこの境界へ戻る。[外側零](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_ZERO_EXTERNAL.tex)・[片外側の全正則域と同型](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_ONE_EXTERNAL.tex)
- **四交差の両外側・分解可能型。** $p=s+t\ne0$ を実変換で選び、元十五式の消去で $\gamma=1/8$ を得る。$ed\ne0$ の主表示は $f=0$ を含み、補境界は変数変換と多項式小行列式の特殊化で処理する。正則域は $\mathcal A\mathcal C\mathcal G_+\mathcal G_-\ne0$ で、単元小行列式による colon と完全対合から全点の十分性が従う。$\mathcal G_\pm=0$ では二つの可逆な表示と四次の下界37を用い、$\mathcal A\mathcal C=0$ は同じ七次障害を使い次元121以上となる。固定点の二次式 (FBO7) の判別式と三つの終結式は、各許容値で異なる二根がともに正則となることを保証する。これで外側の個数と交差支持により分けた九区分が尽き、既出表示で二十二族と五孤立類となる。[境界の帰着](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_DECOMPOSABLE_BOUNDARY_ATLAS.tex)・[正則域と固定点](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_DECOMPOSABLE_COMPLETE.tex)・[九区分の表](proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_NONDECOMPOSABLE_REGULAR.tex)

二重分裂型の登録手順 `code/verify_cy_one_commutator_double_split_<名>.py` 32件のうち、32件すべてが全工程を完走した。三交差分解型で次数7、5、4の下界121、57、37を再現した。対角・三交差の元 Schur 方程式からそれぞれ302本・166本の Gröbner 基底を再生成し、体積の必要条件を照合した。片外側および両外側分解型の境界で、次数7の次元121を再現し、$\mathcal G_+=0$ の次数4の次元37も確認した。これで階数4の全16射影の点検を終えた。二つの最終非共有射影の全41出力は固定版と数学的内容が一致し、実行時間の欄を含まない28件はすべてバイト一致した。固定版と別の作業コピーで元の各検証器を実行した後、固定版から `python code/compare_cy_split_certificates.py 再計算側のcertificatesディレクトリ` を実行できる。CY 統合証明書の SHA-256 で固定入力41件を確かめ、両方の PASS と内容を比較する。13件には実行時間があり、指定位置の `elapsed_seconds` だけを内容比較から除く。バイト一致の件数も別に表示する。

### 二交換子の七射影と非共有 Segre 型

四次式への積写像の核は、巡回トップの非零な対称ブロックを含む。可換多項式環の一意分解から、階数3の関係の像は二変数の全二次式となる。第四の式をその二変数の二次式を法として取り、残る二変数の二次形式の階数と、その根基上の混合係数の階数で五型に分かれる。階数4の関係では二つの二次元一次式空間の積が得られ、その和の次元3、4が別の二型を与える。各型の積写像の核は一本なので、型の区別は基底によらない。[七射影の証明と元の巡回方程式](proofs/CY_TWO_COMMUTATORS_PROJECTION.tex)

非共有 Segre 型では体積零から二生成元自由商が得られる。体積非零では $T^2=\delta I$、$T$ は行列式形式について自己共役かつ跡零となる。$\delta\ne0$ の二つの非退化固有平面にはそれぞれ反射があり、共役を恒等成分で実現できる。$\delta=0$ の像の次元は0、1、2で、次元2の二つの等方平面族を実変数のブロック交換が入れ替える。量子族では $q=-1$ で全ブロック線型群に増大し、他の許容値ではトーラスと位数4の巡回置換が残る。

二孤立型の正則性は六関係からも確認できる。$N_1$ は $k[a,b]$ に、$c$ を $a,b$ と反交換させて加えた後、$d$ を自己同型 $\tau(a,b,c)=(-a,-b,c)$ と斜導分 $\partial(b)=-8ac,\ \partial(a)=\partial(c)=0$ で加える。$ba-ab$ の斜微分は $-8(aca+a^2c)=0$、$cb+bc$ の斜微分は $-8(cac+ac^2)=0$ で、$ca+ac$ の像も零である。$N_2$ では $c,d$ が順に $k[a,b]$ の自己同型 $(a,b)\mapsto(-a,-b+8a)$ とその逆 $(a,b)\mapsto(-a,-b-8a)$ を実現する。後者は $c$ を固定して第一拡大に延びる。どちらも次数一の反復 Ore 拡大で、Shen–Guo の既照合の結果から次元4の Koszul AS 正則性が従う。本文の巡回トップと三対合が中山恒等性を与える。[二孤立型の表示と全自己同型](proofs/CY_TWO_COMMUTATORS_DISJOINT_SEGRE.tex)・[次数付き Ore 拡大の一次資料](literature/CURRENT_COMPARISONS.md)

共有 Segre 型では、$x_{11}\ne0$ の候補から得る実関係 $ab,bc,ca$ が任意の長さの非零 bar サイクルを与える。$x_{11}=0,\gamma\ne0$ は小行列式と残る Schur 成分 $-\gamma$ が矛盾し、両者零は自由商か実平方で排除される。Veronese の $q=cd,c^2,c^2+ad$ では、階数1の対称 Gram 残差と $4r_0r_2-r_1^2=0$ を元の関係に戻し、平方または指数成長商を得る。$q=ac$ は最後の交換子が $ad,ac,ab$ の場合に分かれ、前二つを排除し、最後は $kx_8=-3\gamma/4\ne0$ により一軌道に規格化できる。(VM1) の四重なり、双対の完全対合と全自己同型の加法因子も確認した。[共有型の三周期](proofs/CY_TWO_COMMUTATORS_SHARED_EXCLUSION.tex)・[外側三型の排除](proofs/CY_TWO_COMMUTATORS_VERONESE_RANK_POSITIVE.tex)・[混合階数一](proofs/CY_TWO_COMMUTATORS_VERONESE_MIXED_RANKONE.tex)

$q=ac+bd$ では $\gamma=0$ のとき Gram の直交補に等方ベクトルがあり、実平方関係を得る。$\gamma\ne0$ では $YJ_cY^{\mathsf T}=\gamma A$ から階数3の冪等作用素が得られ、元の階数条件への逆向きが従う。非等方・零・非零等方の三場合に対し、$\iota(3)=-1/5$、固定値 $t=-1,1/3$、同じ体積 $-2/9$ を持つ別軌道 $I$ まで照合した。(VL) が一般に全射でも移動を与える四係数には一次元の核が残ることを本文で明示した。元の (VR) の四重なりでは $t(3t+1)(t-1)$ の零点以外に分母がなく、$\gamma^4$ の小行列式は全許容域で単元である。[混合階数二と七型の系](proofs/CY_TWO_COMMUTATORS_VERONESE_MIXED_RANKTWO.tex)

再計算した6本は `code/verify_cy_two_commutators_<名>.py` の `projection`, `disjoint_segre`, `shared_exclusion`, `veronese_rank_positive`, `veronese_mixed_rankone`, `veronese_mixed_ranktwo`。六つとも全工程が合格し、固定版の証明書とバイト単位で一致した。

### 三交換子の滑らかな先頭三次と中心商

$\alpha$ 型で $a=0$ とした三次巡回ポテンシャルの三収縮は、滑らかな三次 $F$ の三偏導関数の独立性によって独立になる。三関係を四次の三位置に挿入した $81\times81$ 行列の階数66が全 $Q,R$ に共通の正確な条件である。Iyudu–Shkarin の原表から例外の三つの級数を展開し、次数4が17、24、21となることを再計算した。残る正則な三次元商の一意な三次交差は、元の四次トップの左 $a$ 収縮が持ち上げる。中心元の次数1までの正則性とこの全射を合わせて Le Bruyn–Smith–Van den Bergh の条件を満たす。[中心拡大と有限四次判定](proofs/CY_THREE_COMMUTATORS_REDUCTION.tex)・[三論文の仮定と表](literature/CURRENT_COMPARISONS.md)

九つの変曲点から非共線な四点の射影枠を選び、曲線を保つ有限候補を全て比較する。勾配行列の可逆小行列によって $Q$ の三係数を消す平行移動は一意で、残る相対倍率は $Q,R$ に重み1、2で作用する。$Q=R=0$ の連続倍率も残す。`code/verify_cy_alpha_smooth_cubic.py` が十九係数の Taylor 恒等式、四例の階数57、66、66、66を再現した。二つの Hesse 三次の例ではそれぞれ1,296枠から216の配置変換を得る。曲線・体積まで保つ変換は順に9と18で、証明書は固定版とバイト一致した。[滑らかな場合の定理と全同型](proofs/CY_ALPHA_SMOOTH_CUBIC.tex)

### 三交換子 α 型の特異・零の先頭三次

節点型では $\gamma\pm\rho/2$ がともに非零なら、順序 $b<c<d$ で唯一の重なり $dcb$ の二経路が一致し、下位の $Q,R$ と独立に中心商が正則となる。どちらかが零のときは語順の反転で両境界が対応する。$\gamma=1,\rho=2$ で節点、割線と円錐曲線、三角形の各商の四文字の語を、二項関係による同一視と単項関係による消滅だけで計数した。残る類はそれぞれ17、21、24個である。尖点型で $\gamma=0$ の商は $k[b]/(b^2)$ と $k\langle c,d\rangle/(c^2,dc+cd)$ の自由積で、交互積を数えると $(1+t)/(1-2t)$ を得る。[節点の計数](proofs/CY_ALPHA_NODAL_CUBIC.tex)・[尖点の自由積](proofs/CY_ALPHA_CUSPIDAL_CUBIC.tex)・[二項関係だけの独立検算](../code/verify_cy_alpha_binomial_boundaries.py)

節点では先頭対の安定化群が $\gamma=0$ で $S_3$、非零で $C_3$ になる。下位係数の重み1、2を戻し、特殊な $C_4$ と $C_2\times S_3$ を含む持ち上げを確認した。尖点の旗の倍率は先頭対に忠実に作用し、$Q=0$ で $R$ が残る場合の二乗根も保持される。三角形・割線型では各64支持の格子、接線型では加法群作用の九断面、共点三直線では $BC(B+C)=0$ と特殊な傾きの安定化群を照合した。二重直線の十三型、三重直線の四型では成分独立性と実際の持ち上げを追い、零先頭式では $\operatorname{rank}[2S\mid r]=3$ が二つの許容型だけを与える。[十層の統合](proofs/CY_ALPHA_ZERO_LEADING.tex)

### 三交換子 β 型の特異スキームと全同型

$X\times q$ の成分が互いに共通因子を持たない場合、分数体上の関係 $v=aX+bq$ に外積を取り、最大公約数1から $b,a$ が多項式となる。よって関係加群の基底は次数1、2の二列で、飽和イデアルの商の Hilbert 関数は次数3以降7。復元行列の任意の核ベクトル $q'$ は、指定された被約七点で消える三次式 $X\times q'$ を与える。これは飽和イデアルの三次部分に属するため $B(X\times q)$ と書ける。一次関係の一意性から $B=tI$、発散零から $q'=tq$ となる。$B$ の可逆性を仮定せずに階数17を示した。非被約の枠付きの場合は、点集合を保つ全行列を取った後に二次共変式を課す。実例では台の四対称のうち二つだけが残る。[七点の復元](proofs/CY_BETA_SEVEN_POINTS.tex)・[非被約な例と三角形支持](proofs/CY_BETA_FINITE_FRAMES_TRIANGLE.tex)

枠なしの支持では、局所 Artin 環の長さと飽和性から、三角形または三点が共線な四点の被約イデアルの各生成元の七乗で台を正確に検査できる。非不変な二点では各局所長さが6以下なので $z^6$ の次数6での包含で足りる。長さの和が7のため二点交換は自己同型にならない。残余格子の指数は4以下で、位数3の元は成分従属を強い、位数2の元はアフィン零点または成分従属を強いる。不変な結合直線の十型では $B_\alpha$ の二つの階数低下値 $1,-1/3$ と $D_a$ の $a=0$ での群拡大を照合した。三共線点の二つの $C_4$ は実行列の平方が $\operatorname{diag}(1,1,-1)$ となる。一点支持の被覆に用いる複素数上の四標準形は、有理係数モデルへの共役を有限型方程式として扱うことで任意の代数閉標数零体へ移る。四型の最初だけが成分階数2で脱落する。[一点の場合](proofs/CY_BETA_ONE_POINT.tex)・[不変な結合直線](proofs/CY_BETA_TWO_POINTS_INVARIANT.tex)・[非不変な二点と統合](proofs/CY_BETA_TWO_POINTS_NONINVARIANT.tex)

正次元の特異集合では $c_0=(X\times q)/g$ に $X\times\operatorname{curl}c_0=-(1+\deg c_0)c_0$ を使えば、一次因子は巡回行列と共変一次式の組、二次因子は二次形式と根基外の方向に帰着する。前者はスカラー加算と倍率を許す Jordan 三型、後者は階数と等方性で五型。一次因子で固有値三点が等差列をなすとき、中央の固有値だけを選ぶ場合には成分独立性が失われる。二次因子では共変式の倍率 $r/t$ を除いた行列が全安定化群を与える。[一次因子](proofs/CY_BETA_DIVISOR_LINEAR.tex)・[二次因子](proofs/CY_BETA_DIVISOR_QUADRATIC.tex)

再現には共通帰着の `code/verify_cy_three_commutators_reduction.py`、十個の `code/verify_cy_alpha_*.py`（先頭三次ごとの元検証器）、九個の `code/verify_cy_beta_*.py` を個別に用いた。20個とも全工程が合格し、再生成した各 JSON の SHA-256 は `certificates/cy_complete_certificate.json` の固定値に一致した。追加の `python3 code/verify_cy_alpha_binomial_boundaries.py` は標準ライブラリだけで三つの商について次数4の次元を計算する。

### 三交換子の外積階数一・二と定数階数の鉛筆

**外積階数一。** 非退化な二変数形式を $bc$ に移して得る二段の Ore 拡大では、二乗の中心元を含む三つの関係をねじれ導分が保つ。全係数で PBW 基底を持つため、中心元二つの正則列も明示基底から確認できる。退化形 $b^2+ac$ の九係数空間では、稠密な $h_8\ne0$ 上で次数5の次元58を与える消去の全82ピボットが有理数の単元。元の関係行列で階数上界を閉包に移すと、残りの係数でも必要値56を超える。可換二平面内の積に因数分解する場合は対角 Tor の平方または二閉路で排除される。七係数の同型作用では $d\mapsto-d+2\mu a$ の加算を含め、72支持・高々10候補を照合した。[正則性と退化境界](proofs/CY_RANKONE_MIXED_REGULARITY.tex)・[全軌道](proofs/CY_RANKONE_MIXED_ORBITS.tex)

**外積階数二。** 左判別式が零の開部分では単項式商の交互語により $\dim A_{20}\ge 2048$ を得る。その閉部分 $h_8=h_7=0$ には $a,b\mapsto0$ から $k\langle c,d\rangle/(d^2)$ への全射もあり、ここでも全係数で指数増大する。右境界は旗の交換で一致する。両判別式が非零の三表示（指定二係数の非零個数が0、1、2）では、重み $1,1,2$ の多項式環に沿った融合積の左右の自由性を交互語基底で確認した。誘導加群の完全列で、Tor の写像の正次数の階数は $(1,1)$ で2、$(2,2)$ で1。二次の $a\mid b-b\mid a$ は長さ3の内部次数2の境界になり得ない。三次では余核と核が各 $2t^3$、四次では核 $t^4$ のみで、全 Tor が対角に集中する。巡回トップの外側小行列式 $-wx^3,w^3,-1$ は各許容域で非零である。二重零の72支持、片側零の固定直線と126支持、両側非零の16変換を元の旗に戻して、層間の同型も除いた。[判別式境界](proofs/CY_RANKTWO_BOUNDARY.tex)・[全 Tor の計算](proofs/CY_RANKTWO_REGULARITY.tex)・[同型の三層](proofs/CY_RANKTWO_ALL_ORBITS.tex)

**外積階数三の入口。** 列形式に共通零点があれば二生成元自由代数への商がある。列係数階数二の割線型では、右 twist 後の可換双対の基点から次数三の核ベクトルが得られる。逆に核の二変数三次式を一次式と二次式に因数分解し、Hankel ブロックの像を同じ平方ベクトルに載せる。片方の比例係数が零の場合も平方根を取れるので、重根や共通根を含めて $\det T\ne0$ が正確な条件となる。二点だけに支持された因子対の六候補では $s^3t,st^3$ だけが残る。列係数階数三では、第三収縮の階数4、Frobenius 双対、二つの中心元と四つの次数一生成元との八つの積の独立性を全て満たしても、九次で次元230となる元関係の例を再現した。中心商の双対で $uF,vF$ の実際の非可換積を本文に書き、対称持ち上げの $1/2$ を追えるようにした。[列係数階数二](proofs/CY_RANKTHREE_COLUMN_TWO.tex)・[九次で外れる例](proofs/CY_RANKTHREE_LATE_OBSTRUCTION.tex)・[中心商](proofs/CY_RANKTHREE_CENTRAL_PENCIL.tex)

**定数階数の鉛筆。** 最大小行列式の共通因子の次数が零なら、三つの二次小行列式は二変数二次形式の基底になる。従って核円錐と列の Veronese 円錐の順序付き対を復元できる。相対作用素の六型の全てで、七 Hankel 係数の $\det H_4\ne0$ は正則性に必要十分である。二本の apolar 四次式に共通零点があると $H_4$ の非自明な核が生じる。互いに素な四次式が Clifford 基底ごとの成分でも正則列になる理由を次数の移動で明記した。半単純二重・スカラー型では $\rho=-1$ も符号変更で十二の重なりの許容域に入り、三 Jordan 型では36の重なりが全パラメータで解消する。三固有値型は判別式の四単根から滑らかで連結な二重被覆を得る。次数4の直線束の切断環が Koszul となることを Polishchuk の定理の等号条件で確認した。[六型](proofs/CY_RANKTHREE_CONSTANT_PENCILS.tex)・[正則列と Frobenius 対合](proofs/CY_RANKTHREE_CONSTANT_FROBENIUS.tex)・[三固有値型と原典](proofs/CY_RANKTHREE_ELLIPTIC_KOSZUL.tex)

二つの apolar 四次式の二次式倍は六次形式の空間内で次元六を張るため、直交する六次汎関数は射影的に一意。これにより双対の自己同型から元の代数の全同型へ戻る。スカラー型では二点支持なら $s^3t^3$ のみ、半単純二重型では行列式が恒等的に零でない106支持が反転で60型になる。Jordan 型では非自明な平行移動はモニック多項式を固定できず、残る符号作用が偶奇で決まる。三固有値型では四基点の同一置換を二つの射影直線に実現し、元の六関係でも一致する候補だけを残す。例外の $A_4$ を含め高々24比較である。[スカラー型](proofs/CY_RANKTHREE_BINARY_SEXTIC.tex)・[半単純二重型](proofs/CY_RANKTHREE_DOUBLE_CONIC_ORBITS.tex)・[Jordan 型](proofs/CY_RANKTHREE_JORDAN_ORBITS.tex)・[四基点型](proofs/CY_RANKTHREE_FOURPOINT_ORIGINAL_ORBITS.tex)

再実行した元検証器は `code/verify_cy_<名>.py` の次の23件で、全工程が合格し、元入力から出力した各証明書の SHA-256 は CY 統合証明書に登録された値に一致した。

```text
rankone_mixed_orbits
rankone_mixed_regularity
rankthree_apolar_obstruction
rankthree_biform
rankthree_binary_sextic
rankthree_central_pencil
rankthree_column_two
rankthree_constant_frobenius
rankthree_constant_pencils
rankthree_double_conic_koszul
rankthree_double_conic_orbits
rankthree_dual_clifford
rankthree_elliptic_koszul
rankthree_fourpoint_original_orbits
rankthree_jordan_orbits
rankthree_jordan_pencils
rankthree_late_obstruction
rankthree_pencil_fourpoints
rankthree_quadratic_center
ranktwo_all_orbits
ranktwo_boundary
ranktwo_double_zero
ranktwo_regularity
```

七点復元は別に、同一ホスト上の空の作業領域に固定版 `db02b86e` の `code/verify_cy_beta_seven_points.py` 一つと空の `certificates/` だけを置いた。新規 Python 3.12.14 仮想環境に SymPy 1.14.0、mpmath 1.3.0 をインストールして実行すると、外部資産なしで SHA-256 `816837264af2bc6502596124f6598794853bbaba97dcff78febeeefc74583760` の JSON を再生成できた。既存の証明書は出力後の比較にのみ用いた。

### 階数低下鉛筆の全閉係数と交換子四本以上

小行列式の最大公約因子が二次なら核列は定数になる。得られる二次の行列鉛筆を異なる二根、Jordan 二重根、スカラーに分ける。スカラーは第三収縮の階数が不足する。純平方列の商には平方関係一本だけの自由代数が残る。異なる二根の共有型は $\alpha\beta(g_1g_3-g_2^2)\ne0$、非共有型は $pq(h_1h_3-h_2^2)\ne0$ が必要十分。共有型で $g_1=0$ なら $g_2$ が可逆。$g_1\ne0$ のチャートでも二行の線型結合が $-(g_1g_3-g_2^2)/(4g_1)$ を与えるため、ピボットは許容係数で同時に消えない。中心商の二重次数成分は二つの純部分と二文字の二次商から数え、16個または9個の右イデアルに対する23本の colon 等号を全次数で確認した。非共有型の $\rho=-1$ は比較が16から32に増える。共有型の $g_1=g_3=0,\ g_0+g_4+1=0$ では二持上げが反交換し、四元群上の拡大が分裂しない。[核の帰着](proofs/CY_RANKTHREE_CONSTANT_KERNEL.tex)・[二型の Koszul 性](proofs/CY_RANKTHREE_TWO_DROP_KOSZUL.tex)・[共有型の同型](proofs/CY_RANKTHREE_TWO_DROP_SHARED_ORBITS.tex)

割線 Jordan 型の条件 $r(h_0h_2-h_1^2)\ne0$ のもとで $h_0\ne0$ と $h_0=0,\ h_1\ne0$ は全点を覆う。両方で完全積対合と九イデアルの filtration を確認した。接線 Jordan 型は $h(g_0g_2-g_1^2)\ne0$ で、平方零正規元 $z$ の消滅イデアルは $zD$。商の節点二次曲面と二つの中心二次式の正則性から双対の完全積対合を得る。正規化に残る有限群も係数の消失ごとに点検した。小行列式の共通因子が一次の場合に残る五つの排除型では、純平方列から直接増大を得るか、元の代数の商の九次元数 $233>220$ で除外できる。この排除には中心元の正則性の仮定を要しない。[割線](proofs/CY_RANKTHREE_SECANT_JORDAN_REGULAR.tex)・[接線](proofs/CY_RANKTHREE_TANGENT_JORDAN_REGULAR.tex)・[一次低下の排除](proofs/CY_RANKTHREE_LINEAR_RANKDROP.tex)

Veronese 型の混合項が非零なら Plücker 関係に $-3\gamma^2/8$ が残る。零なら二変数二次形式の射影直線が平方の円錐と交わり、対角 Tor と両立しない。交換子四本では可換三変数環上の Ore 表示で二つの偏導関数が独立となる係数だけを残し、二変数 Hamiltonian のアフィン変換と残るスカラーの作用を比較した。交換子五本では可換中心平面上の二次式の階数が1か2、六本では多項式環となる。[Veronese 型](proofs/CY_VERONESE_EXCLUSION.tex)・[四交換子](proofs/CY_FOUR_COMMUTATORS.tex)・[中心平面](proofs/SCALAR_LARGE_COMMUTATORS.tex)

以下の14件の元検証器 `code/verify_<名>.py` を再実行し、出力証明書の SHA-256 を CY 統合証明書と照合した。四交換子に使用した `code/verify_quadruple211_cy_constant_orbits.py` も合格し、再生成した証明書は保存版とバイト単位で一致した。

```text
cy_four_commutators
cy_rankthree_constant_kernel
cy_rankthree_linear_rankdrop
cy_rankthree_secant_jordan_orbits
cy_rankthree_secant_jordan_regular
cy_rankthree_tangent_jordan_orbits
cy_rankthree_tangent_jordan_regular
cy_rankthree_two_drop_disjoint_orbits
cy_rankthree_two_drop_disjoint_regular
cy_rankthree_two_drop_koszul
cy_rankthree_two_drop_shared_orbits
cy_rankthree_two_drop_shared_regular
cy_veronese_exclusion
scalar_large_commutators
```

### 位数二の三対一・二対二の符号固有空間

**三対一の正負両方。** 奇関係の階数は二で、交代行列 $K$ が非零ならその像は二平面 $W$。両射影が同型なので奇関係は可逆作用素 $H$ のグラフで、$\det H=\epsilon$。$K=0$ なら分離語とトップの収縮が同じ一次元の奇三次空間に入るが、先頭が $t$ の係数が違う。補方向二次までの変形では (FH2) の Schur 補、二つの独立な補直線移動、四次補正の左核条件を検算。四つの独立な重なりから三次商次元が20以上で、終了する六規則の三次正規語が20なので PBW が全許容係数で従う。[内在平面](proofs/SEMISIMPLE_DIRECT328_BINARY_HYPERPLANE.tex)・[二次まで](proofs/SEMISIMPLE_DIRECT333_FILTERED_BINARY_HYPERPLANES.tex)

三次固有線型を全係数で検算できるよう、元検証器に多項式恒等式を加えた。六関係の語 $xy,xz,zz,tx,ty,tt$ 上の小行列は行列式1。元トップの同じ六行・六列の行列式は係数に依存しない非零定数で、全列が元の関係の行列を通じて復元される。$x=0$ の三次商では、$zz,ty,tt$ の三語で左右収縮座標の行列式がともに非零定数。全表示で左・右どちらも (CH5) の全三関係を張る。これは (CH1) の自由係数を不定元とし、二符号と $h$ の両根の全八通りについて確認した。$c=0$ は正則候補から後で除かれ、これらの階数計算自体はその境界も含む。$c\ne0$ なら $y^2,t^2,tz-h^{-1}zt$ の正規性と有限次元商で多項式増大を得て、三生成元補題と正規一次拡大を適用できる。非固有線では $m\ne0$ が必要で、二つのモニック Ore 商の合併は $k[e,s,g]$ 上自由。その正規正則列を除いた二次 PBW 商と倍率 $\gamma$ により、$D=0$ で有限自己同型因子が $\mu_2$ から $\mu_4$ に増えることも従う。[三次固有線](proofs/SEMISIMPLE_DIRECT334_CUBIC_NORMAL_HYPERPLANES.tex)・[全係数の検算](../code/verify_semisimple_direct334_cubic_normal_hyperplanes.py)・[非固有線](proofs/SEMISIMPLE_DIRECT335_CUBIC_NONNORMAL_HYPERPLANES.tex)

三重正の純四次型では、(PH2) の階数三の対称空間に等方ベクトルがあり、(PH3) の射影から $\zeta^2=-1$。射影が両方零の枝には $yz,tz$ が生成する自由な語が残る。規格化を保つ倍率が $xytt$ の係数を $\pm\gamma^4$ 倍することを本文に記した。非零係数は1にでき、(PH1) の $\zeta,p,h$ の八点の各々で全群は $\mathbb G_m\times\mu_8$。左右の四次収縮、六関係、三次挿入の階数44、両モニック商の恒等式を八点すべてで確認した。三重負の純四次型では (QH2) の五行を元の巡回条件に戻した。第五行の $d\ne0$ は $e=f=0$ の商での有限濾過と同じ自由基底により $d=0$ へ戻せる。第二行では正規列の順が $e,G,s$ となる点も照合した。[正の八点](proofs/SEMISIMPLE_DIRECT338_POSITIVE_HYPERPLANE_COMPLETE.tex)・[負の必要条件](proofs/SEMISIMPLE_DIRECT336_QUARTIC_HYPERPLANE_MODELS.tex)・[負の十分性と群](proofs/SEMISIMPLE_DIRECT337_NEGATIVE_HYPERPLANE_COMPLETE.tex)

**二対二の入口。** $1+ct^2+t^4$ の跡と交代行列の偶数階数より奇関係は二本か四本。片方の純四次が零で奇関係二本の場合、割線の実平方または逆向き二語、接線の三次小行列 $\pm d^3$、母線の指数増大商により全候補が外れる。四本の場合は (BI1) の行列式差が非零で両純関係が可逆。四つの重なりの計数により全閉値で PBW が従う。片側に純項を戻す際の四次小行列の最大公約数は二つの符号で $(p-1)^3(p+1),(p+1)^2(p^2+1)$。各根で核を直接求め、Jordan 平面には追加係数がない。[均衡型](proofs/SEMISIMPLE_DIRECT330_BALANCED_INVOLUTION22.tex)・[純項一つ](proofs/SEMISIMPLE_DIRECT331_ONE_PURE_INVOLUTION22.tex)・[奇階数二の排除](proofs/SEMISIMPLE_DIRECT332_ONE_PURE_ODD_TWO_EMPTY.tex)

両純項がある場合、奇関係四本で平方因子があれば、一補文字の三次元 Ore 基底、接線の全係数 PBW、または割線の六関係への可逆な Klein コサイクルで判定する。非退化因子では (NP2) の四行を $d=0$ と $uv=0$ で分ける。対称退化で $uv=0$ なら二語 $y,yfe$ が自由な商、非対称退化では逆向き二語で除外される。Klein 作用を使う行では元トップの倍率が $-1$ となり、コサイクル後の中山が恒等になる。通常同型は各行の元の二平面で (NP4) により比較する。奇関係二本・交代語零では両混合関係が可逆な三対象だけが残り、二因子が退化する境界は元関係の商で排除した。[平方因子](proofs/SEMISIMPLE_DIRECT343_PURE_SQUARE_PENCIL.tex)・[四行の判定](proofs/SEMISIMPLE_DIRECT344_BOTH_PURE_NONDEGENERATE_FACTOR.tex)・[分離した混合関係](proofs/SEMISIMPLE_DIRECT340_SEPARATED_MIXED_COMPLETE.tex)

**二本の奇関係のうち交代語がある場合。** (RP1) の Segre 母線では長さ $2n$ に $2^n$ 個の語を持つ商があり排除される。隣接行列が特異な接線は二符号で六段の filtration が働き、零パラメータでのみ自己同型群に位数4の因子が加わる。割線では三成分・反対角の退化を元の平方・増大商で除外し、残る反対角の八段、対角の階数二の九段と階数三の八段の colon を確認した。可逆接線は $b(2b^2+1)(b^2-1)\ne0$ が必要十分。$b=\pm1$ では五次の元挿入行列の階数が966で商次元58、許容域では二次双対の23右イデアルが filtration を与える。Plücker 座標の共通因子を除いて平面を延長するため、$b^2=-1$ で直線が合流しても次元が落ちない。[隣接特異の接線](proofs/SEMISIMPLE_DIRECT349_TANGENT_FILTRATION.tex)・[対角割線](proofs/SEMISIMPLE_DIRECT348_DIAGONAL_SECANT_FILTRATION.tex)・[可逆接線](proofs/SEMISIMPLE_DIRECT345_TANGENT_OPEN.tex)

可逆割線では $h=(\kappa+1)a^2$ とおくと、許容条件は $\kappa(\kappa+1)(2h+\kappa)(a^2-1)\ne0$。$a=\pm1$ の次数五の下界58は元の関係挿入の階数上界を特殊化して両曲線全体に及ぶ。許容域を軸・$\kappa=-1/2$・三つの曲線とその外に分けた。一般部分では斉次終結式で二枝各四点が単根かつ交わらないことが分かり、八点上で左右核と、共通の次数二の元が張る直線を取れる。検査点 $(\kappa,a,c)=(1,5/2,6)$ を使える理由は、係数被覆が既約で、各有限エタール成分の像が開かつ閉であること。恒等式自体は全係数での擬除算から得ており、核と比例係数を各点で延長できる。例外の $\kappa=1,2a^2=1$ は八周期の一次零化と十六平面で検算。フィルトレーションを生む二つの主イデアルの共通部分は $fE$ で、$\mathrm{ann}_r(f)=I(Z)$ の短完全列が全次数の線型性を与える。$c=0$ の同時交換の平方は中山で、群の有限因子は $\mu_4$。$c\ne0$ では $\mu_2$ となる。[被約八点と三曲線](proofs/SEMISIMPLE_DIRECT345_SECANT_THREE_CURVES.tex)・[交わりの完全列](proofs/SEMISIMPLE_DIRECT345_SECANT_SPLIT_PAIR.tex)・[全閉値](proofs/SEMISIMPLE_DIRECT345_SECANT_SURFACE.tex)

三対一・二対二に用いた元検証器32件が完走した。`code/verify_semisimple_direct` の後に下記の名前と `.py` を付けて実行する。三次商の適用先の `code/verify_triple31_eighth_extension.py` も合格した。三次固有線の強化後のスクリプトは、別の空ディレクトリにその一ファイルだけを置き、上記の新規 Python 3.12.14・SymPy 1.14.0 環境から `python -I` で実行しても合格した。


```text
328_binary_hyperplane
329_balanced_binary_planes
330_balanced_involution22
331_one_pure_involution22
332_one_pure_odd_two_empty
333_filtered_binary_hyperplanes
334_cubic_normal_hyperplanes
335_cubic_nonnormal_hyperplanes
336_quartic_hyperplane_models
337_negative_hyperplane_complete
338_positive_hyperplane_complete
339_separated_mixed_full_planes
340_separated_mixed_complete
341_one_complement_two_planes
342_multigraded_cocycle_descent
343_pure_square_pencil
344_both_pure_nondegenerate_factor
345_mixed_rank_two_pencils
345_secant_axis
345_secant_branch_curves
345_secant_dual
345_secant_flag_curve
345_secant_half
345_secant_one
345_secant_one_collision
345_secant_surface
345_secant_unit
345_tangent_open
346_tangent_drop
347_sparse_secants
348_diagonal_secant_filtration
349_tangent_filtration
```

### スカラー原始四乗根で空基点を排除する含意

基点が空なら一般の四式は二次完全交差を与える。中次の完全対合で残る二式を二次形式に移すと、共通根基が二次元以上なら鉛筆に階数一の形式が出るので $\dim B_3\le1$。次元1なら逆三次式に必要な変数は三つか四つ。三変数の場合、括弧写像の像次元 $18-10=9-1$ から対称積の像が三次元 Lagrange 部分空間となり、追加の一関係から中心に非零の平方が出て矛盾する。四変数の場合、五つの立方和写像の微分の平方自由部分は $2(\mathbf1\mathbf1^{\mathsf T}-I)$ で可逆。$\dim K^{(1)}=1$ 上で括弧像の階数は常に15なので、一般点で得た次数二の非零中心元の存在はベクトル束の階数条件として特殊点まで延長される。交代中次対合は非零中心元を許さない。[二つの Hilbert 関数](proofs/SCALAR_QUARTER_EMPTY_BASE_CYCLIC_RANK_JUMP.tex)・[三変数](proofs/SCALAR_QUARTER_EMPTY_BASE_TERNARY_INVERSE_CUBIC.tex)・[四変数](proofs/SCALAR_QUARTER_EMPTY_BASE_QUATERNARY_GRADIENT.tex)

$B_3=0$ なら基点自由な二次射影は有限で次数の積が8。次数2の被覆の対合は正規化に延びるため、混合語の反交換と原始四乗根の巡回が矛盾し、像の次数は8。二つの独立な像二次関係は Bézout で排除される。一つの場合も階数六は第二二次式の幾何、階数五は平面二次曲線上の共通零点、階数四は積の二平面と次数二の非零中心元の存在という閉条件で排除できる。階数三では二段の Hilbert–Burch 行列の対角ブロックに可換な対はスカラーであり、冪零対の右上ブロックも $L=0$ への制限で零になる。従ってトレース零の符号対合の射影極限から正の偶数階数の別関係が得られ矛盾する。像二次関係がないと (QS2) の $A\Omega$ は交代となるが、(QS3) の階数二の冪零の場合にも実平方関係が生じる。二ネットの接階数24、混合九積および巡回階数60を `code/verify_scalar_quarter_empty_base_dense_projection.py` で再計算し、`code/verify_scalar_quarter_empty_base_syzygy_endomorphism.py` で両根の三つの語恒等式を再現した。[有限射](proofs/SCALAR_QUARTER_EMPTY_BASE_BIRATIONAL.tex)・[像二次関係の階数別排除](proofs/SCALAR_QUARTER_EMPTY_BASE_QUADRATIC_IMAGE.tex)・[巡回からの平方](proofs/SCALAR_QUARTER_EMPTY_BASE_SYZYGY_ENDOMORPHISM.tex)

### 原始四乗根の純交換子数と一交換子の支持

四交換子なら対称射影は二次元。三位置を同じ変数で収縮すると、対称・対称成分が等しい巡回解の差について $q_0O_0x+q_1O_1x=0$ となる。共通一次因子があっても、消去後の交代行列の像は高々一次元なので零。残りは完全交代であり巡回固有値が合わない。非零トップなら二つの二次式は共通因子を持ち、高々三変数の部分空間への射影が同じ対称・対称成分を持つのでトップ全体を固定する。必要な四変数支持に反する。元の二軌道の全27係数の階数と、得られる平坦化階数2、4でも照合した。五・六交換子は非恒等スカラーの大交換子排除を適用する。[四交換子の証明](proofs/SCALAR_QUARTER_FOUR_COMMUTATORS_EXCLUDED.tex)

三交換子では対称・対称成分零の15次元の核と Jordan 境界、非零の四つの射影および共通因子型を点検した。階数条件を通る七候補のうち一つは四次商の次元37（必要値35）、三つは三次商の次元22、22、23（必要値20）で除外される。残る TC、CL、CH の六規則は四つの三文字重なりを解消するので PBW 基底を持つ。Koszul 双対は同じ Hilbert 級数の有限 Frobenius 代数へ全射し、従って同型である。零成分から生じる Ore 拡大 F を加え、各符号で四同型類となる。TC の二根交換、CL の三次元トーラス、CH の順序反転、F の三次元生成空間の一般線型群を区別した。冒頭の例では、添字順の係数を1として、反転一対ごとに $-q_{ij}$ を掛けて異なる四文字の全24係数を作ると、一文字巡回で係数はすべて $i$ 倍になる。関係係数を保つ文字置換は恒等と順序反転の二つ。[三交換子の代表と群](proofs/SCALAR_QUARTER_THREE_COMMUTATORS_COMPLETE.tex)

二交換子では共通因子の排除、線型シジジーから直線または滑らかな円錐曲線への帰着、円錐曲線の四射影、直線の場合の四つの交差次元を点検。内側円錐曲線の最後の型は五本の多項式シジジーで一般階数を上から押さえ、全特殊化でも三次商が少なくとも21。Segre 型は零位相の九つの Jordan 境界、非零位相の全量子パラメータと冪零代表を含めた。接線型は二孤立類、二直線型は三つの階数条件の全候補を扱う。各符号で円錐曲線と交差二直線は $q-q^{-1}$、Segre は $q^4+q^{-4}$ が軌道を分離し、三つの一変数族と六追加類を得る。二重根で増える群も原証明と照合した。[15依存の一覧と統合](../code/verify_scalar_quarter_two_commutators_complete.py)

一交換子の空基点は、四次 socle の完全対合から得る階数一の二次形式が完全交差の基点を与えてしまうため除外される。一点支持の最終段階では、局所長5以下から勾配階数と制限写像で長さ1、2に絞る。二次元シジジー支持の四配置では、低次数の巡回制約の核次元が12、12、12、13で、Schur 恒等式 (Q1SY2) が階数六に反する。非分解可能交換子は socle と零化イデアルから長さ3以上を強制し、二重点は直線上の定階数束の核 $\mathcal O(-3)$ からシジジーがちょうど二本となる。最後の単純点・分解可能交換子では $(K):q_0$ の完全列が長さ3以下を与えるのに対し、非零一次シジジーは平面上の二次完全交差により長さ4以上を強制する。最終検証器の範囲は数値条件で、長さの推論は本文で確認した。入力となる六つの平面ネットの持ち上げは下記の旗による分類で調べた。[長さ・交換子の帰着](proofs/SCALAR_QUARTER_ONE_POINT_REDUCED_DECOMPOSABLE_REDUCTION.tex)・[最終完全列](proofs/SCALAR_QUARTER_ONE_POINT_COMPLETE.tex)

有限基点のうち同一平面内に四点がある場合は、三点共線なら直線全体が基点になる。一般位置の四点へ正規化し、二開集合の48次と7次の小行列式、残る六定数配置（核が10次元に増える点では140 Pfaffian に対する六つの $H_j^2$ の所属式）を確認した。残る五点の射影は三角形型である。四独立点を座標に取ったときは63支持を24置換で十軌道に分ける。追加基点の非零座標の対積は完全グラフをなすため、一辺・三角形・全六辺だけが候補。全六辺の追加点 $x=y=1$ は排除され、他の四点集合間の同型は単項行列なので辺数が異なる支持を分離する。[平面四点](proofs/SCALAR_QUARTER_PLANE_FOUR_POINTS_COMPLETE.tex)・[標識を忘れた分離](proofs/SCALAR_QUARTER_FOUR_INDEPENDENT_POINTS_COMPLETE.tex)

四独立点の代表内では、隣接二辺の二重基点の接方向から安定化行列が対角となり、$\lambda'=\epsilon B\lambda/A$ で零と非零だけが残る。三角形の除外比 $[1:\pm1]$ は三次商が21次元。正則域では平面内の四点と外の一点、Ore 変数の作用を保つ変換から $\theta=0,-1/4$ の追加対称を得る。四角形の追加対象は、四段の左イデアルにおける全次数の colon 等式を確認して Koszul 性を得る。一辺境界では157個の主 Pfaffian の所属式を元関係へ戻すと二生成元自由商となり、七次で $128>120$。行列族では $\det M=0$ を核ベクトルの四連続積で排除し、$M\mapsto iM^{-1}$ は二孤立点を交換する場合に対応する。五・六辺の族の同型では三つの matching 積のうち二つの和になる成分が一意であるため、許容パラメータを動かす可能性は逆数だけである。[一辺の行列族](proofs/SCALAR_QUARTER_EDGE_MATRIX_COMPONENT_COMPLETE.tex)・[四角形](proofs/SCALAR_QUARTER_CYCLE_COMPLETE.tex)・[五・六辺](proofs/SCALAR_QUARTER_SIX_EDGE_LINE_FAMILY.tex)

正次元基点では、既約平面曲線の次数が3以上なら五つの二次式がすべて平面方程式の倍数となり、次元が足りない。空間を張る場合は四独立点を選べる。一つの直線がある場合は、その消滅空間 $L$ に対する $\dim(U\cap\operatorname{Sym}^2L)=1,2,3$ が全分岐である。全二変数二次式を含む場合の自由商、非退化鉛筆の21所属式、退化鉛筆の41所属式と例外根の三次次元下界を点検した。退化鉛筆の許容域では $r\ne0$ の $\lambda\sim-\lambda$、$r=0$ の $\rho=1$ で増える一軌道を区別する。階数二の一二次式では $\lambda=(-1\pm i)/2$ の全係数を排除し、$\lambda=-1$ の付加係数は零と非零に分かれる。階数一では全 $\eta$ の四つの重なりと定数の四次小行列式1から AS 正則性を得る。滑らかな円錐曲線、交差二直線はそれぞれ二類で、Ore 微分が先行関係を保つことと全自己同型を照合した。七行間は被約曲線の形、孤立点数、交差次元と二次形式の階数で分離する。[正次元七行と依存](proofs/SCALAR_QUARTER_POSITIVE_DIMENSIONAL_BASE_COMPLETE.tex)

一点での平面二次式ネットは、勾配の階数 $0,1,2$ と二変数二次式の階数・共通因子で六型に尽きる。制限次元二以下は十五模型と54所属式で排除される。単純な二つの平面ネット $R_0,R_1$ の安定化群はそれぞれ二次元トーラスと $\mathbb G_m\times S_3$。平面方程式の平方を含む旗と含まない旗を分け、平方なしの場合は $R_0$ の六一般核・33境界核、$R_1$ の35核で、全ての必要な三次式が零となることを確認した。[六ネット](proofs/SCALAR_QUARTER_ONE_POINT_PLANE_NETS.tex)・[分岐ネットの旗](proofs/SCALAR_QUARTER_ONE_POINT_RAMIFIED_NET_SQUAREFREE_FLAGS_EXCLUDED.tex)・[三次ネットの旗](proofs/SCALAR_QUARTER_ONE_POINT_CUBIC_NET_SQUAREFREE_FLAGS_EXCLUDED.tex)

残りの一点ネット $F,C,D_0,D_1$ は、平面方程式 $a$ の平方が五次元射影に入るかで旗を分けた。$F$ の最後の旗では三変数四二次式の基点自由な空間を双対行列束の四型に帰着し、残る七行に元関係の二閉路を作る。$C$ では平方旗の17完全核と32所属式、平方なし旗での八核・29所属式および横断旗の $8i\xi_3^2$ の非消滅、最後の15完全核を照合した。$D_0$ では平方旗44核のほか、$c\in W$ か否かで平方なし旗が三つと二つに分かれる。二つの混合旗の一般核だけでは不足し、境界を再計算した計24核と19核で必要な六三次式が消える。$D_1$ では平方旗の二曲線が交わる $k=-1$ と平面変更の小行列式を確認した。平方なしの釣り合い旗は二つの座標で判定因子の和が $-4$ となるので同時消滅せず、方向旗は有理曲線の除外点を含む31完全核で覆われる。長さ上界は、三二次完全交差を脱斉次化した長さ8の代数で $F_2$ が積対合の汎関数の核となり、残りの二式のイデアルが次元3以上を持つことから従う。[肥厚ネット](proofs/SCALAR_QUARTER_ONE_POINT_FAT_NET_COMPLETE.tex)・[曲線状ネット](proofs/SCALAR_QUARTER_ONE_POINT_CURVILINEAR_NET_COMPLETE.tex)・[二重軸](proofs/SCALAR_QUARTER_ONE_POINT_DOUBLE_AXIS_NET_COMPLETE.tex)・[混合軸](proofs/SCALAR_QUARTER_ONE_POINT_MIXED_AXIS_NET_COMPLETE.tex)・[有限長の上界](proofs/FIVE_QUADRICS_FINITE_LENGTH_BOUND.tex)

有限三点では平面制限の鉛筆を排除すると、平方旗・横断旗がそれぞれ支持数1、2、3の三型となる。最後の横断旗の零境界では二つの小行列式の線型結合が1、残る境界は (QFT14) の対合でそこに移る。二座標平方旗だけに $Q_0,Q_1$ が残る。非零 $\kappa$ に対し (QTF17) の三二次式の共通射影零点はなく、二次完全交差の双対の twist に (QTF19) の Ore 拡大を施して存在を得る。全安定化群の有限部分は双方 $C_4$、連続部分の次元は2と1である。[六旗の被覆](proofs/SCALAR_QUARTER_THREE_POINT_FULL_TRANSVERSE_FLAG_EXCLUDED.tex)・[二類の存在と群](proofs/SCALAR_QUARTER_THREE_POINT_TWO_COORDINATE_FLAG_COMPLETE.tex)

有限二点の全平面制限が四次元なら、定階数鉛筆の核 $\mathcal O(-3)$ から二元四次式の五係数に帰着する。51次元の元空間で三つの模型の完全核を計算し、$\lambda=\pm1$ でも別の小行列式128で完全性が保たれる。各模型で三つの Pfaffian 恒等式 (Q2FC8) が支持直線上の二次式を恒等零にするため有限性に矛盾する。平面三次元の場合の正則な代表は局所長4と1を持つ第三ネットの Ore 拡大である。元の六関係で $pq-rs\ne0$ の全域で微分が先行関係を保ち、$a,d$ の二つの平方直線を固定または交換する安定化群から、$PQ\ne1$ の非順序対、$h\ne0$、孤立パラメータ型の三欄に分かれる。最終型で増える $S_3$ は三乗根の対角作用と交換から得られる。[全平面四次元の排除](proofs/SCALAR_QUARTER_TWO_POINT_COMPLETE.tex)・[Ore 表示と全群](proofs/SCALAR_QUARTER_TWO_POINT_THIRD_NET_ORE_MODEL_COMPLETE.tex)

三交換子の二つの検算は、空の証明書ディレクトリと下記の7本の追跡済みソースだけで再現できる。Python 3.12.14、SymPy 1.14.0、mpmath 1.3.0 で、上から順に実行した。両証明書の SHA-256 はそれぞれ `bd47647a343dd7d790e87687819e80f455503f2a95fc9684d5a540d6e63f9061` と `5b7e5c27d3b9e1479e35ea1670a81f4cac8f0b982a108413a113ae5ed57900b4` で、固定版とバイト単位で一致した。

```sh
stage=$(mktemp -d)
python3.12 -m venv "$stage/venv"
"$stage/venv/bin/python" -m pip install "sympy==1.14.0" "mpmath==1.3.0"
mkdir -p "$stage/code" "$stage/certificates"
for name in cy_three_commutators_reduction double_jordan22 resonance22 scalar_large_commutators scalar_quarter_three_commutators_projections scalar_quarter_three_commutators_complete x_full22
do
  cp "code/verify_$name.py" "$stage/code/"
done
"$stage/venv/bin/python" "$stage/code/verify_scalar_quarter_three_commutators_projections.py"
"$stage/venv/bin/python" "$stage/code/verify_scalar_quarter_three_commutators_complete.py"
```

一交換子の二点・三点・四点以上を統合する際には、三点の95所属式の二段積、二点の第一・第二ネットの全旗と第三ネットの平方・平方なし旗、四独立点の全六辺についても元検証器を実行した。全六辺の一般域で必要な15恒等式は元の165個の Pfaffian に戻して計算し、三因子の被覆は $P^2=\sum_r A_rF_r$ で確かめた。$P=0$ の matching 対角線と加法条件の三直線の計算は別に実行した。純交換子一本以上について今回選んだ元検証器は計125件で、各出力を as4 の `c8596019` に固定した証明書と個別にバイト比較して全件一致した。共通の依存から主張を組み立てる検証器では、論証自体は上記の各依存本文で点検した。プロジェクト整合性検査と全体 atlas の74有向行・五段上界・右 twist・標準単冪復元の検査も合格した。

### 零交換子・正次元基点の五射影と有限長上界

対称射影 $U$ は六次元。四独立基点を持てば、平方自由二次式の空間全体となり基点はその四点だけである。従って正次元の場合、被約基点は平面に入り、二次以上の既約平面曲線の消滅二次式は高々五次元なので直線を含む。二直線を同時に消す二次式の空間も高々五次元なので、この直線は一意である。直線の二次イデアルの超平面 $U$ を定める汎関数の二変数部分と、剪断で消せない混合部分の階数から全五型を得る。巡回核の次元は順に17、20、17、20、18。[五射影の導出](proofs/SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_PROJECTION_GEOMETRY.tex)

$Q_2$ では495個の主 Pfaffian から得る479個の原始式と、対称・対称ブロックの Pfaffian を可逆にする式が単位イデアルを生成する。$Q_{0,2}$ は混合部分を保つ逆転置作用により二変数二次式の二軌道へ帰着し、いずれも単位。$Q_{0,1}$ は零行の自由商を除いた三模型について、四次体上の共役根を含む全域で三次商が少なくとも22次元となり排除される。$Q_{1,0}$ は二ベクトルの階数1の三軌道を単位計算、階数2を三次商の下界21で排除した後、$r(r-1)(r^2+1)\ne0$ の $r\sim r^{-1}$ と二追加型が残る。四重なりは全域で解消し、$r=-1$ の群は $\mathbb G_m^2\times\mathrm{SL}_2$ まで増える。$Q_{1,1}$ の開集合では $\lambda'=(B/A)^4\lambda$ で零と非零の二類。境界の二模型の三次商は、五自由係数を残してそれぞれ23以上、22以上であり、後者では $z^4-8z^2+8$ の四つの埋め込みも保持した。三次商の下界は原始多項式行列の階数が特殊化で増えないことによる。[全五型と分類表](proofs/SCALAR_QUARTER_ZERO_COMMUTATORS_POSITIVE_BASE_COMPLETE.tex)

Singular 4.4.1 と依存ライブラリを既存の8ハッシュから復元し、元の版検査と全イデアル列の検査を含むコマンドを実行。射影分類、二つの生存射影の開域・境界、三排除型、例・集計の元検証器計11件が合格し、再生成した11 JSON と21個の Singular 入力が `c8596019` の追跡版とバイト一致した。$Q_2$ の単位計算は新しい一時ディレクトリにパッケージを再取得してもう一度再現した。[取得・検算手順](audits/LOCAL_SINGULAR_SETUP.md)

有限非空の場合、三二次完全交差の長さ8の脱斉次化で、残る三二次式は $F_2$ 内で独立である。完全な積対合の汎関数が $F_2$ で消えるため、これらの生成する非零イデアルは $F_2$ の外にも元を持つ。従って次元が4以上、商の長さは4以下である。各分割と終端の公表点検は以下に続く。[有限長上界](proofs/QUADRICS_FINITE_LENGTH_GENERAL_BOUND.tex)・[有限基点の依存](proofs/SCALAR_QUARTER_NONEMPTY_AND_THREE_BASE_SPECTRA.tex)

### 零交換子・有限長四の十五射影と四独立点の十二支持

線形包は被約支持でなく基点スキーム $Z$ の線形包を取る。全空間を張れば四つの一次切断が四次元環 $H^0(Z,\mathcal O_Z)$ の基底を与え、$U=(I_Z)_2$。長さの分割と、局所長四・埋込次元二での積対合の階数一・二から九模型となる。平面内なら $U=dV+\langle q_1,q_2\rangle$ で、二つの二次式の完全交差は長さ四となる。直線と長さ三以上で交わる場合は共通成分を持つので除かれる。曲線的な一点では $c/a=\alpha t^2+\beta t^3$ の二次係数が非零で、一次切断を取り直すだけで滑らかな二次式と接線の平方を得る。埋込次元二では長さ一のソクルが積対合の非退化性を与え、二つの等方直線から平方二式を得る。六つの平面模型と九つの非退化模型で、巡回条件は階数48、核は18次元。[非退化九模型](proofs/SCALAR_QUARTER_FINITE_FOUR_PROJECTION_KERNELS.tex)・[平面六模型](proofs/SCALAR_QUARTER_PLANAR_FOUR_PROJECTIONS.tex)

平面内は二重点と二単純点の二類、四単純点の $s\sim-s\sim s^{-1}$ の族が残る。前者の四重なりと定数トップ小行列式、後者の双対の正則列と例外 $s^2=\pm1$ での自己同型を確認した。非退化で非被約な場合は $J$ と Jordan–Ore 族、曲線的な $3+1$ の共鳴 $u=1/2$、非曲線的な $3+1$ の $\Gamma$ を、全係数の消去と正則性から照合。残る五模型は全変数支持、成長または単位イデアルで排除される。[平面の結論](proofs/SCALAR_QUARTER_PLANAR_SIMPLE4_COMPLETE.tex)・[非退化の結論](proofs/SCALAR_QUARTER_FAT4_GOR_EXCLUDED.tex)

四独立単純点の七から十一反復では、84支持軌道のうち71軌道で展開済み単位恒等式を確認し、残り13軌道も有理数上で再実行した。九・十反復族は $s(1+4s^4)\ne0$ 上の十三本のモニックな規則の58重なりと、T31 の部分代数上の自由性から扱う。環の変更のスペクトル系列で対角差は零と一だけ。差一への微分はなく、その極限は $k[CD+DC]$ 自由加群の部分加群である。一方、同じ中心元の像は有限な対角 Yoneda 代数で冪零なので差一は消える。二次双対の有限次元性だけに Koszul 性を帰していない。$s^4=-1/8$ も含めて関数体の恒等式と全許容値の単元条件を照合した。[七〜十一反復](proofs/SCALAR_QUARTER_ZERO_COMMUTATOR_HIGHER_WEIGHTS.tex)・[正則性](proofs/SCALAR_QUARTER_CUBIC_EXTENSION_REGULARITY.tex)・[原典T31](literature/CURRENT_COMPARISONS.md)

十二反復は四係数の正規化後、元の495個の Pfaffian と $hP-1$ から再生成した。十ブロックで $M=AB$ を有理数上で全成分検査し、ピボット列は単位、$A$ の行列式は法 $2147483647$ で非零。最後の二ブロックは階数2325、2362で、行列式は順に1354692188、682824170。三次103式と二次4式、元の496式、四つの支持座標の積の逆元から Singular 4.4.1 が単位基底を返した。十個の圧縮入力は元パスとハッシュで固定し、manifest は as4 に残す。元入力の各バイトを照合した。[行空間補題と最終消去](proofs/SCALAR_QUARTER_TWELVE_RATIONAL_ROWSPACES.tex)・[元入力と段階順](../research_inputs/scalar_quarter_twelve_rowspaces/manifest.json)

### 零交換子・有限長三の張る平面と二重点の所属検査

長さ三の四座標切断は一次従属で、直線上の長さ三では二次式が直線全体で消える。従って唯一の平面を張り、平面への制限像は三次元である。$d\notin W$ の13補空間では、平面の各支持点で $d$ が局所環でも零になる理由を補った。$d\in W$ の18旗は三せん断の勾配行列と残る持上げ係数から得られる。四つのネットでの内訳は $7,13,7,4$。四標準開集合の既存検算に加え、一つの開集合 $D(a+b+c+d)$ の外の射影零点が空であること、商環の長さと一次切断の階数を直接検算した。31模型では長さ三で $d=0$、旗から外れる9模型は長さ四で全空間を張る。巡回行列は31模型とも階数51、核次元15。[31射影の証明](proofs/SCALAR_QUARTER_FINITE_THREE_PROJECTION_GEOMETRY.tex)・[幾何検算](../code/verify_scalar_quarter_finite_three_projection_geometry.py)

一点支持の11模型では平方零の四型を指数増大商または単位イデアルで、曲線的な七型を原始イデアル、指数商または実際の平方関係で排除した。最後の曲線的な旗では逆 Pfaffian 行列から $d\otimes d\in R$ を導く。すると $A^!$ が $k[D]$ へ全射し、解消補題から得た有限次元性に矛盾する。[平方零](proofs/SCALAR_QUARTER_FINITE_THREE_SQUAREZERO_COMPLETE.tex)・[曲線的三重点](proofs/SCALAR_QUARTER_FINITE_THREE_CURVILINEAR_COMPLETE.tex)

二重点と単純点の13模型では五射影が三つの一変数族と三孤立類を与え、八射影は空である。非零持上げ旗の五つの左イデアルの colon 計算は定数小行列式で全許容値に特殊化できる。最後の二非零係数の模型で五次商の次元57は全許容値の下界を与える。補空間 $\lambda=010$ の旧局所化での最初の全域検算は60秒で終了しなかった。代わりに495個の元四次式をすべて保持して $P=1$ で二つの平方の所属を検査した。$z^3=h$ の自由拡大で $P(zv)=1$ として元の局所環に所属が降りる。続く25本の条件は従来の $hP=1$ で全列を検査。残る孤立正則類の四重なりと左トップ小行列式 $-i/64$、全自己同型群を再現した。表の三族・三孤立類の成否と、この旧経路の時間切れは区別する。[二重点・単純点の統合](proofs/SCALAR_QUARTER_FINITE_THREE_DOUBLE_LAMBDA110_EXCLUDED.tex)・[平方の下降](proofs/SCALAR_QUARTER_FINITE_THREE_DOUBLE_LAMBDA010_COMPLETE.tex)

環境は本体の Python 依存と Singular 4.4.1。別の場所にインストールした場合には実行ファイルを環境変数 `AS4_SINGULAR` で指定する。次のコマンドは順に十ブロックと最終消去、31射影の幾何、二重点の二段消去・正則性、全列を調べる修正の検査を行う。最後は保存済み90入力の成功に加え、旧 `size` ループが見逃した既知の偽の所属を新しい `ncols` ループで棄却することを確認する。元の局所化の計算も `--original-global-squares` で実行できる。

```sh
python code/verify_scalar_quarter_twelve_rowspace_certificates.py
python code/verify_scalar_quarter_finite_three_projection_geometry.py
python code/verify_scalar_quarter_finite_three_double_lambda010_complete.py
python code/verify_singular_ideal_column_audit.py
```

保存済み全列検査の90個の有効な Singular 入力について、各模型の原始方程式から新しく生成した入力が、独立した修正記録の全90件の SHA-256 と一致した。通常の検算で直接開く入力と、それを指す証明書を正しい全列版にそろえた。棄却用の旧入力は検算用の履歴に保存している。十二支持の入力は本体の固定ファイルを用い、新しい外部資産は要しない。[修正記録](../certificates/singular_ideal_column_audit_certificate.json)・[全列の回帰検査](../code/verify_singular_ideal_column_audit.py)

三単純点の一支持補空間では、二次曲線上の二つの正規化 $v_3=0,1$ について、元の48行64列の三次関係行列の階数43を $\mathbb Q(i)(r,t)$ 上で二通りに再現した。従来の簡約行列による $M=AB$ と、FLINT で21自由列の座標行列 $N$ に対し $MN=0,\ N_{\rm free}=I_{21}$ を検査する手順である。後者と43個の非零ピボットは同じ全成分の因子分解を与える。固定検証器の通常実行は後者、従来の経路は `--sympy-rref` で選べる。31射影を参照する集計についても全98個の現用 CAS 入力の SHA-256 を検査し、参照先の二つの更新を反映した。[一支持補空間](proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_LAMBDA1_COMPLETE.tex)・[31射影の索引](finite_three_classification.json)

三支持補空間では、$q=(r+T)/(s+1)$ が零になる境界 $s=1,T=-r$ を元の表示に戻し、交換作用の後に $q'=-1$ になることを確認した。318個の係数の分母、十五成分での対合、全零・二零の成長障害、曲面と一零曲線の分離を再計算した。この段階で残った一零曲線の消去・各特殊値の正則性は次節で点検した。再計算で所要秒数だけが変わった三証明書は、数学的な全項目の一致を検査して固定版を保持した。[三支持補空間](proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_LAMBDA3_COMPLETE.tex)

### 有限長三の三単純点七射影

二支持補空間では $n=1/4,1/2$ で主 Pfaffian が消える。$n=3/4$ では次数0から5の次元が $1,4,10,20,37,66$。残りは $T^2=(i/2)(2n-1)(4n-1)$ の二次拡大上で十一の左イデアルの積空間と colon を照合した。全支持の旗では $z=0,-1,-2,\pm\sqrt2$ を除き、入れ替え $z\mapsto2/z$ は固定点を持たず、自己同型群は $\mathbb G_m$ となる。軸・二辺の旗、一支持補空間の検証器も完走した。[二支持補空間](proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_LAMBDA2_COMPLETE.tex)・[全支持旗](proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_FULL_FLAG_COMPLETE.tex)

三支持補空間で低三成分のうち一つが零のとき、Schur 行列の階数が落ちる隅を含めて九つの元検証器を再実行した。二本の除去曲線は元関係の次数5または6の増大で排除され、$F=0$ の十四の例外も検査に含む。隅に残る二つの表示は同型で、$u(4u^2+1)\ne0$、$u' =\pm u$ の一族を与える。全値での正則性はフィルトレーションから従う。[一零境界](proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_LAMBDA3_ONEZERO_BOUNDARY.tex)・[隅の全値](proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_LAMBDA3_ONEZERO_CORNER_REGULAR.tex)

低三成分が非零の曲面では候補被覆、開域、$T=0$ と残る境界二曲線について四つの元検証器を実行した。境界二曲線では小行列式の最大公約数、四次テンソルの256係数と六関係の96係数を再現。対合 $(r,s,T)\mapsto(1/r,-s/r,T/r)$ の固定点 $r=-1,T=0,s^2=2$ でのみ位数二の自己同型が増える。上記13件の再生成証明書を固定版と照合し、可変な所要時間を除く差はなかった。これで一点支持11、二重点と単純点13、三単純点7の31射影を照合した。空20・非空11は**射影**の個数であり、一つの射影が複数の同型類を持つ。[曲面と曲線の分離](proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_LAMBDA3_COMPLETE.tex)・[31射影と98入力の集計](finite_three_classification.json)

### 有限長二の一点支持と二被約点の乗法束

局所二重点の非零交代対合を排除し、零対合では同じ三次元関係空間 $E$ を張る左右の三収縮を得る。三つの四次テンソルの一階収縮を自由 Ore 拡大で比較すると、歪導分について $D(E)\subset TE+ET$ が従う。このため三元基礎は得られた表示に埋め込まれる。Q と W では量子平面の定義関係に歪導分を施して零を確認。C では $x^2,y^2$ を順に除き、平方零正規元 $y$ でさらに割ると $x,z$ の交互語だけが残る。これから $H_B(t)\le(1-t)^{-3}$ を得て、非退化な三次テンソルの多項式増大補題の仮定を満たす。四つの元検証器が Q のアフィン直線、W の一点、C の二直線を除いた射影平面の対合商、二次ジェット、安定化群の例外点を確認した。[Ore 表示](proofs/SCALAR_QUARTER_DOUBLE_POINT_TERNARY_ORE.tex)・[三族と全同型](proofs/SCALAR_QUARTER_DOUBLE_POINT_COMPLETE.tex)・[三元基礎に用いる原典](literature/CURRENT_COMPARISONS.md)

二被約点では結合直線への二次式の制限像が一次元である。像が零なら直線自体が基点となるからである。その核の五次元空間から一様束の六配置を識別した。非一様束の階数低下では二つの横断ネットへの帰着、平方関係の障害、正規元による Ore 表示、二成分の交差を含む曲面の正則性と同型を本文と元検証器七件で照合。一様束の分類検算と、三重根配置 $\mathrm U_3$ の二つの単位イデアルも合格した。[六配置](proofs/SCALAR_QUARTER_TWO_POINT_UNIFORM_PENCIL_ATLAS.tex)・[非一様束](proofs/SCALAR_QUARTER_NONUNIFORM_TWO_POINT_COMPLETE.tex)・[三重根配置](proofs/SCALAR_QUARTER_TWO_POINT_UNBALANCED_TRIPLE_COMPLETE.tex)

二被約点の統合定理で、階数一配置 $\mathrm B_1$ 全体の参照が固定射影 $Q=cd$ の証明に限られていた。その参照を九つの追加式の分類と (QDQ1) の終端表に訂正した。固定射影は非空四型のうち $\mathrm T_0$ のみである。$\mathrm U_{21}$ にも追加式を分類した後の四境界、二固定軌道、一変数族それぞれの証明先を補った。この訂正が直接確認するのは依存の被覆である。[二被約点の定理](proofs/SCALAR_QUARTER_TWO_REDUCED_POINTS_COMPLETE.tex)・[全九型の終端](proofs/SCALAR_QUARTER_RANKONE_DIAGONAL_ONE_EXCLUDED.tex)

階数一の九型では、$\mathrm D_0$ の対合が持ち上がらない枝を平方関係で排除し、持ち上がる主部三変数族と境界二変数族の全値を元検証器で再現した。$\mathrm S_0,\mathrm J_0,\mathrm T_0$ の全許容値・同型・群、$\mathrm S_1,\mathrm J_1,\mathrm T_1,\mathrm T_2$ の消去も再計算した。$\mathrm D_1$ は $t^2+6t+1=0$ に帰着し、両根で関係 $(a\pm ib)^2$ を得て排除する。この帰着に必要な $v_1\ne0$ には次の追加検算を用いた。[九型の分類](proofs/SCALAR_QUARTER_RANKONE_DIAGONAL_ONE_EXCLUDED.tex)・[対角主部と境界への帰着](proofs/SCALAR_QUARTER_RANKONE_DIAGONAL_COMPLETE.tex)

$v_1=v_4=v_5=v_8=v_{10}=0$ の枝は従来の十五の縁付き Pfaffian のみの計算では90秒で終了しなかった。三つの $v_1=0$ 境界を同時に $P=1$ で扱う予備計算も90秒で時間切れとなった。通常の検証器では元の三境界を別々に保ち、この零枝に限り、同じ全十二次元核の交代行列から生成した八次主小行列の Pfaffian 全495式に五零条件を直接代入して追加する。階数六なら全式が消える。十五の縁付き式と $P\,t(t+1)$ の可逆化はそのままで、有理数上の基底は単位となり全入力列が零に還元された。他の二境界は従来の入力のまま合格。従って $t(t+1)P\ne0$ の全値で $v_1=0$ は不可能である。旧経路の再現用オプションは `--schur-only`。登録済み検証コマンドは同じである。[元の核からの検証器](../code/verify_scalar_quarter_rankone_traceful_squared_open_reduction.py)・[三境界の証明書](../certificates/scalar_quarter_rankone_traceful_squared_open_reduction_certificate.json)

### 二被約点の釣り合い非退化型の五形式

[全二被約点定理](proofs/SCALAR_QUARTER_TWO_REDUCED_POINTS_COMPLETE.tex) の帰着を [五形式の正規化](proofs/SCALAR_QUARTER_BALANCED_NONDEGENERATE_COMPLETE.tex) と照合した。二進族は I の原点である。統合証明で参照から漏れていた IV、V の対象と同型を明記した。IV は符号ごとに一点、V は逆数対合による商である。二進族の全曲線と固定 $T=t^2$ のファイバーを区別し、例外ファイバーの点数を書き加えた。元検証器は十三行列のノルムと残余 $990\times10$ 行列の階数九を再現した。III は通常親の排除から唯一の比率 $1/2$ の正則性までの個別検証を実行した。IV・V の元検証も通過した。

[第一形式の存在](proofs/FIRST_I_GLOBAL_PROJECTION_EXISTENCE.tex) では長さ四の標識被覆、十五の境界 Pfaffian、正則性を与える二つの交差対合を照合した。単根 $h$ で $h^3\ne1$ なら $t=0$ でも主 Pfaffian 非零部の長さは二以上。両端が同時に現れるときは内部に損失がなく、両端がないときは二つの順序で高々二単点を失う。原点では $V=w+2/w$ の二次式から各標識に相異なる非零点が二つ残る。\(\Delta=0\) 上の排除には元の二重根閉分類を使用し、二十一個の飽和成分と反射の同定を再検算した。原点も含む正方向を例外表の出力から独立に確認した。

- `code/verify_first_I_global_projection_existence.py` が元の四次式から端点、交差の偏微分、原点での因数分解を有理係数で再現した。
- 第一形式 $t=0$ の元検証器で、旧本文パスが固定値と異なり停止した。歴史的ラベルを含む元のバイト列をそのパスに復元した。主稿は重複しないラベル版を使用する。二百八十六入力の閉分類検証が通過し、`code/verify_first_I_parent_replay.py` 通常実行は五百十四入力の生のハッシュと既保存の全行実行記録を確認した。今回の通常実行では四百九十四行の全再生成をしていない。
- **一般二重根の三つの一次必要条件。** 514入力を固定した親から元の1665ソース・二標的を再構成し、828段と300列への選択を経て、二重根面の元行列を再生成した。300列の SHA-256 は `50dae0b8ca492dc4e492e891f39615802ca71f263d157d59763944b9a0f0475b`、特殊化行列は `debebf6a77591d05d007cfaee5037bbf223881ede1d873c543c80a39e5eff6b2`。固定値と一致した。標的1666・1667について、分母を戻した整数多項式の全494行ずつが一致した。共通分母の二変数次数は $(46,43),(46,41)$。$x=y=-1,\ t^2=2$ の二例では一次式の中央の値は $(2/3)(\pm i-1)\ne0$ であり、一般必要条件を閉面全体に延ばせないことも元係数で確認した。FLINT 2.9 での全工程ラッパーは900秒に達して停止したが、起動済みの整数段階は807秒で全988行を完走した。両方の出力を保存済み証拠に突き合わせた。整数段階の成功とラッパー全体の成否は別に記録する。
- FLINT 3.1.0（共有ライブラリ `libflint.so.19.0.0`）で、同じ `code/verify_first_I_parent_replay.py --run` が元入力から全工程を772.3秒で完走した。固定514入力、元行列のハッシュ、二標的各494行、閉反例の両符号は既存の完全実行記録と一致した。整数行検査は504.8秒であり、900秒上限と全行の照合は元のままである。一般二重根で使う三一次式の必要性とその特殊化限界をここまで追試できた。通常実行の受領記録には経過時間と作業ディレクトリが入る。元の固定証拠を保持するには別の作業ツリーで実行する。コンパイラには `AS4_FLINT_INCLUDE` で FLINT ヘッダーを含む include ディレクトリ、`AS4_FLINT_LIBRARY` で同版のライブラリを指定し、MPFR/GMP ヘッダーも検索パスに入れる。
- 第二形式では八つの直接依存の固定値、標準化、二本の座標軸、同時根曲面、一般開集合と判別曲線の元検証が通過した。一般開集合の検証では元の 495・700・594 成分と五つの枠変換を復元した。

第二形式の統合で、$D=y^2(x^2-4y)$ に対し $C=L-2D$ なので、$xyD\ne0$ 上で二つの例外曲線は交わらない。$r^2=x^2-4y$ と置いて (QBGd238) の積を $\mathbf Q[x,r]$ で展開すると $4096LC$ に一致する。$L=0$ で $r=y^{-1}-y^2$ を代入し、$C=0$ で $r=(xy-2)/(3y)$ を代入して $9y^3=2(xy)^2+xy-1$ により割ると、反対根の $H_2$、それぞれ $H_1$ は恒等的に零となる。残る根が消える点は $D=0$ の別枝である。二パラメータ族の十分性では、39の階数条件のうち非定数因子が残る5条件に $z\delta-1$ を加えた単位イデアルがあり、コロンの包含と次元一致は二次被覆の分岐値にも及ぶ。$A_y$ 族と $\mathcal B_{x,r}$ 族の全閉係数を含む。[第二形式全体の式 (QBGd231–240)](proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_COMPLETE.tex)・[一様な十分性](proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_SIMULTANEOUS_SURFACE_UNIFORM_AS.tex)

### 二被約点の非釣り合い型

[三単根の全同型](proofs/SCALAR_QUARTER_U111_FULL_ISOMORPHISM.tex) で主曲面上の対合の固定点が許容条件に反すること、境界の $p\sim1-p$ と $p=1/2$ の安定化群を照合した。十二の個別検証で、正枝の四つの平面コロン、二重根の成長による排除、非正比率の排除と主・境界の同型判定を確認した。

[二重根の主曲線](proofs/SCALAR_QUARTER_TWO_POINT_UNBALANCED_DOUBLE_CURVE_COMPLETE.tex) では同型不変量 $\lambda=z^2$ が $\lambda(1-\lambda)^2=t^2$ を満たす。許容域の固定ファイバーは $t=0$ で一点、$27t^2=4$ で空、それ以外で三点である。全射影型の帰着、四つの空境界、二つの固定型と主曲線の元検証を行った。`code/verify_scalar_quarter_two_point_unbalanced_double_curve_complete.py` は上の三次式の分岐因子、元の 495 Pfaffian、例外での次数四次元 37 と全許容値での双対のコロン判定を確認した。一次消去の単独実行は Singular の90秒制限に一度達したが、原コマンドを組み込んだ統合検証で同じ制限のまま再実行し完走した。

第二形式の残る $L=0,C=0$ の両曲線でも必要な元の列と正則モデルへの復元が通過した。これで第二形式の八つの元検証を完走した。釣り合い特異型 B2s は [全二被約点定理](proofs/SCALAR_QUARTER_TWO_REDUCED_POINTS_COMPLETE.tex) の二射影を点検した。$zw$ は三点を除く射影直線である。差射影では二標識の正比率族だけが残る。例外直線 $\delta=0$ は $4B=3h^2$ を満たし、重根の次数四成長により排除されるので、その直線上の自由係数は同型分類には現れない。平方自由域では二つの交差対合と四つの平面コロンが Koszul 性を与え、交換は $(h,\tau)\mapsto(-h,-1/(8\tau))$ となる。固定点の候補は $\psi=0$ で排除される。境界・差射影について marked, zw, ex335–338、交差と横断両通常親を含む二十一の元検証を再実行した。

### 有限長一の全ネットと Hesse 族の再現

[非空基点の系](proofs/SCALAR_QUARTER_NONEMPTY_AND_THREE_BASE_SPECTRA.tex) の有限長一の帰着を、二つの横断文字を含む成分 $K$ で分けて本文に示した。$K\ne0$ の根基三次非零では第二基点があり、根基三次零の有限比では全26チャートの消去イデアルの積が元のイデアルに入る。射影入射の閉性により、各チャートの閉包での存在が元の基点を与える。無限比は語順反転と係数共役で零比に戻る。

$K=0$ で三次の左右収縮の可換像の差は一次シジジーである。基点なしのネットは正則列なのでその差は零、収縮の可換化が単射なので三次テンソルは巡回する。純四次部分を内導分で割ると、残る二行の小行列式は $0,F,-F$、$F=pq(p^2+q^2)-p-q$ である。$F=0$ の非分裂三方向の射影化は $\mathbb P^2/C_3^2$。四つの位数三部分群の固有直線は互いに素で、各三直線は一軌道となる。分裂族の四つの除外点では、代表 $(0,0)$ の次数三が隣接する文字の異なる語を数えて22となることも本文に補った。[完全交差の全分類](proofs/SCALAR_QUARTER_ONEPOINT_CI_COMPLETE.tex)

基点ありのネットでは、節点型の $\mathbb A^2/\mu_3$、割線型の $V^5/(U^4W_0)$、三角形型の単一軌道を、第二基点を防ぐ係数条件と照合した。三角形の対角指標行列の行列式は7。割線では剰余 $\mu_5$ が $V$ に忠実に作用する。直線を含むネットの排除は、$\mathbb P^1$ 上で同じ射の次数が3と高々1になる矛盾、および次数三の下界21による。非被約な平面基点上の小行列式消滅は閉点での値だけからは結論できない。普遍点で二つの核ベクトルが恒等的に核に属し、局所 Artin 環上でその二次小行列式が単元となることを確認した。[零成分の全ネット](proofs/SCALAR_QUARTER_ONEPOINT_EX329_ALL_ZERO_TWO_A.tex)・[非零成分の排除](proofs/SCALAR_QUARTER_ONEPOINT_EX334_ALL_NONZERO_TWO_A_EMPTY.tex)

個別再現には `verify_scalar_quarter_onepoint_` を共通の接頭辞として、`hesse_family`、`hesse_isomorphism`、`hesse_complete`、`split_complete`、`direct312_ci_zero_top`、`ci_complete`、`ex323_nodal_phases`、`ex324_cyclic_faces`、`ex325_triangular_twist`、`ex326_triangular_overlap`、`ex328_single_syzygy`、`ex329_length_three`、`ex331_radical_nonzero_empty`、`ex332_beta_zero`、`ex333_finite_all_ratios`、`ex334_all_nonzero_two_a_empty` の各 Python 検証器を使用した。Hesse 同型群では異なる実行間で集合順序だけが変動し、後続の生バイトハッシュに波及した。生成元 $D,F$ の幅優先順の代表で出力順を固定した。全216変換と24作用の集合の一致、全23非恒等作用の固定条件をそれぞれ再計算する。異なる `PYTHONHASHSEED=31,97` で従来の同型証明書とバイト一致、後続の Hesse 全分類・分裂全分類の証明書も固定版と一致した。

### 負恒等の四・三交換子と二交換子の反転奇分岐

[四交換子](proofs/SCALAR_MINUS_FOUR_COMMUTATORS.tex) では反転奇成分の混合階数が非零なら3以上で対称射影の次元2に反する。特異束と Klein 包含・接線は双対五次の非消滅または二生成元自由商で排除される。割線の場合は二つの固有スペクトルが素で二平面に分解し、その一方の符号を反転する twist の対称六関係には、二つの判別因子の非交差により平方がない。Clifford 判定をここで適用できる。四単点では交比の逆数だけが残り、重根を含む場合は各重根上で階数0・1を区別して五類。五交換子以上の負符号では候補の二対二階数は $1,2,4,7$ または零である。両層の元検証器が合格した。

[三交換子](proofs/SCALAR_MINUS_THREE_COMPLETE.tex) の奇成分は三可換元と一反可換元の一点。偶成分では Klein 平面と二重直線の排除、二直線の両階数での中心正則列、滑らかな円錐曲線の接線における指数成長と割線の全閉点を照合した。割線では五中心元上有限な次元二の Cohen–Macaulay 双対から二つの中心二次式で割る。$v\ne0$ のとき Hankel 行列の可逆性が非零共通零点を除く。$v=0$ のときは平面とねじれ三次の交点の行列表現で次数一の生成元が可逆行列に移り、双対は有限にならない。したがって開一般点から境界の正則性を推測する必要はない。混合・二直線・滑らかな円錐曲線の五つの元検証を再実行した。

[二交換子の反転奇成分](proofs/SCALAR_MINUS_TWO_MIXED_COMPLETE.tex) では、混合階数四で二平面の交換が $q\sim-q$ を与え、$q^2=-1$ で零テンソルと三つの冪零配置が分かれる。混合階数三の半単純型では平方係数零の Cayley 条件、非零時の水平階数二・三、等方境界の排除を照合した。冪零型は横断平方の PBW 表示と、補集合での成長と階数による排除に分かれる。六つの元検証器の結果を確認した。反転偶でも Clifford、包含、接線の低階数と合流、割線の平方・一零積・三角・ねじれ三次・混合階数四の十個の元検証を再実行した。有限二元束の非単元ファイバーの適用と各閉点の同型を含む、反転偶分岐全体の論理点検は引き続き行う。

### 負恒等の反転偶二交換子、一交換子と零交換子の混合階数三から五

二交換子の反転偶分岐では、Klein 二次曲面に含まれる直線、接線、割線を区別した。中心二次元を持つ場合は Clifford 表示への帰着、接線は低階数平面と四次元可換 Frobenius 環上の単元による二次正則列を確認した。割線では片側零の商と完全零化元対、混合階数四の排除、巡回階数三の有限ファイバーと曲線の場合を点検した。巡回型では $Z+TZ=B$ が零化イデアルの長さを二以下に制限する。長さ一の単元の選び方を変えても二番目の束は同一であり、長さ二の二条件を二つのモニック最大公約数に書き直した。四重根 $p=(T-1)^4$ の同一剰余行列でも $\lambda=0$ と $\lambda\ne0$ では対角イデアル長が異なる。全同型には剰余点だけでなく四次元環上での両行列の単元倍合同が必要十分である。単元の場合の $(2,2)$ 因子、長さ一の二成分の線束の多重次数 $(3,1)$、接点を含む長さ二の貼合せ、正規二次元で割る順序、失敗時の二つの定数商も照合した。[巡回割線の本文](proofs/SCALAR_MINUS_TWO_EVEN_SECANT_CYCLIC_COMPLETE.tex)

一交換子の偶分岐は標識中心と定値中心を分離し、定値中心が二重線なら次数九の成長、二つの異なる因子なら基点と二次正規列を確認した。奇分岐は階数五の四型、階数四の半単純・冪零、階数三の星と冪零旗を照合した。旗の二次式の二根を区別する判別式、星の三次スタート・消去・混合結合の階数による各開域と零垂直層での分母、平方特異層の bar 複体による全次数の Koszul 判定を確認した。階数五の $(3,1)$ の不適格例は指数増大する二生成元商を持つ。

零交換子・階数三の中心一次元の二乗が零のときは完全零化元による周期列、非零のときは交互の零化元対を経由して三生成元商へ帰着する。半単純の場合を平方方向の個数 0–3 に分け、三元巡回ポテンシャルで左右の収縮、独立な三関係、四次元数15の必要性と正則性の根拠を区別した。階数四は半単純二平面と二つの Jordan ブロックを点検した。半単純の二重軸では、対称積の消去元 $p$ に対する $B_p$ の唯一のブロックが $Q_W$ であり、階数一なら元の平方関係が双対の全次数の非零性を強制する。本文にこの非退化性から中心二元モデルへ進む論証を明記した。階数五は単固有値の冪零型と二固有値混合十三表を照合。後者は $xp$ 四表、空の四表、線型三表、二次二表からなり、最終の両平方層では各基底の四例外 $w=\pm i,\pm v$ と基底・係数の同時反転を確認した。相補十九表の内部の全依存と階数六はこの確認の範囲外である。

登録済みの `code/verify_scalar_minus_two_even_secant_twisted_cubic_growth.py` では既存の語の計算を保持した。固定・非固定の二商で次数 0–9 はともに $1,4,8,13,21,34,55,89,144,233$、必要な次数九の220を超える。追加の有理数上の厳密計算で四重根族の最大公約数、単元変更の恒等式、二つのブロック順序それぞれについて元の六関係の行空間の一致を確認した。二交換子の該当する元検証器10件、一交換子42件（偶と奇の大分類6件、旗と星の36件）、零交換子の階数三14件、四8件、五の単固有値・混合型12件が合格した。各スクリプト名は `code/verify_scalar_minus_` の `two_even_`、`one_`、`zero_rank_three_`・`ternary_`、`zero_four_`、`zero_rank_five_nil_three`・`zero_rank_five_mixed_` 系列、および当該終端の主張台帳から特定できる。

相補十九表のうち、両対合非零・釣り合い層の通常射影では、有理基底の分母、符号付き二重被覆上の射影切断、四点の左右階数と四平面の階数を点検した。$F'$ の六次小行列式のノルムは単元倍で $(a+b)(Q-P)$。$a+b=0$ なら $Q-P=(V^2-R^2)C^2\ne0$、そこで $\partial_V(a+b)=R-s$ が消えれば $C^2=0$ に反する。$Q-P=0$ で $\partial_R(Q-P)=0$ なら $V=s\pm C$ と $(1-Vs)^2=V^2C^2$ より $4sC=0$ に反する。従って零点は単純で、エタールな二つの符号が同時に消えることはない。既知の階数低下が $U=0,\infty$ に移る場合も斉次式で追跡できる。$\eta=q,k^2q$ の二境界には等平方表示での二点または三点の判定を使う。釣り合わない $k=1,R\ne\pm1$ の排除では、モニック基底から全許容基底上の有限自由性、三次体への埋め込み、元の自由語関係行列の全次数の特殊化を照合した。

再計算には登録済みの `verify_scalar_minus_zero_rank_five_four_both_balanced_all_ordinary.py` ほか `rational_base`、`base_open`、`elliptic_flags`、`equal_squares` および `four_both_unbalanced_final` を用いた。さらに `four_both_unbalanced_opposite` と `four_both_balanced_resonant` が合格し、後者では原始四乗根を別扱いにして両符号の次数四の次元37を元の関係から再現した。二つの成長点が一致する $T_1=0$ について、$(R,V,H)=(3,2,(4-3i)/5)$ を追加の固定例とした。$P=-Q=-45/16$、$F_x,F_y$ の根は $5i/6,-105i/2$、$\Psi$ は $7i/2$ を重根に持つ。元の六列で二点の左右および補平面の五つの階数は、重根で $(2,2,2,2,4)$、$U=1$ で $(3,3,3,3,5)$ となる。全基底の主張は上記の小行列式・ノルムによる。

### 負恒等の相補十九表、最大混合階数の重根と位数四の二重固有平面

相補十九表は半単純補面十一表と Jordan 補面八表である。第六形式を $A+B$ とすると、$A=0$ の五表、$B=0$ の四表、いずれも非零の Jordan 補面四表、半単純補面で $A$ の階数一の三表を点検した。$A=0$ の正則側は三次の四つの独立収縮で各書き換えの重なりが解消する。$B=0$ では $m^2+\Delta^2$ で割らず、三つの例外成分の二次元核上の次数四が37になる。階数一の三表は、階数降下後に得られる三表示の次数三、四、五がそれぞれ21、37、59となり除かれる。

Jordan 補面の混合四表で残るのは $A=Q_{xy},B=q^2$ である。元の六関係から $p^2,q^2$ が補平面と可換であり、中心多項式環上の基底 $1,p,q,pq$ と歪 Laurent 環への埋め込みにより一般化 Weyl 代数の両側基底を得る。作用 $T$ の行列を直接計算すると $\det T=-\xi$、判別式は $2\xi(\eta^2+4\eta-4)/\eta^2$。重根となる $\eta=-2\pm2\sqrt2$ で $T_{12}\ne0$ なので固有直線は一本だが、その元 $w$ の平方で割った後も、独立な $v$ および $T^j(v)$ の平方は中心係数環で非零となる。これが各自由成分上の単射性を与え、左右の第三ホモロジーの消滅、Euler 等式による第二ホモロジーの消滅へ進める。両方の $\xi$ で行列式・判別式・非対角成分を[元検証器](../code/verify_scalar_minus_zero_rank_five_complement_jordan_final.py)に追加して照合した。[証明](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_JORDAN_FINAL.tex)

最大混合階数で重根がある四つの Jordan 配置を確認した。単一四次ブロックは $v_0=0$ の矛盾と、非零のときの三つの剪断、十六個の定数ピボットを使用する。二固有値の $(3,1)$ は三チャートが空。$(2,2)$ では $h=i$ を固定すると $mn+i(m-n)=0$ で、$n\ne0,-i$ の群と $m=n=0$ の群の加法因子はそれぞれ一次元と二次元である。三固有値の最終式は $w(a^4+6a^2+1)=0$、交換は $(a,p,w)\mapsto(-1/a,-p,w)$ で $a^2=-1$ は域外。二平面からの二順序の積写像によって両側自由性を得た後で環変更スペクトル列を用いる。$w\ne0$ から $w=0$ への特殊化は固定次元の収縮代数上で行い、内部次数ごとの有限 bar 複体を使う。巡回・固有点の共通帰着二件、単一ブロック・二ブロック・三固有値の三件の元検証器がすべて合格した。[巡回帰着](proofs/SCALAR_MINUS_ZERO_CYCLIC_MIXED.tex)・[三固有値](proofs/SCALAR_MINUS_ZERO_THREE_EIGENVALUES.tex)

位数四、重複平面の十参照行では (FB2) の第三関係に係数と語の間の誤記があり、$a^2-cd+xy\,dc=0$ に訂正した。有理関数体上で元の六行を $ad,bd,aa,ab,ac,bc$ 列に制限した行列式は $x^2y^2$。全トーラス上で可逆なので閉点で代表行が失われない。三生成元の唯一の重なり $dca$ はどちらの簡約でも $a(cd-a^2)/(xy)$ となる。変換 $(a,c,d)\mapsto(ia,-yc,y^{-1}d)$ は第三関係をその負に移すので、$b$ による斜多項式拡大も元表示に一致する。[訂正した表示](proofs/SEMISIMPLE_FOURTH_ROOT_BINARY_PLANE_COMPLETE.tex)・[元検証器](../code/verify_semisimple_fourth_root_binary_plane.py)

相補十九表の残る、半単純補面で対称形式が階数二の三表では、混合四成分の支持を $0,1,2,3,4$ に分けた。零支持はトップの偶次数で、中心二次形式の対合により一般化 Weyl 表示または等方二族に帰着する。単一成分は次数三または四が過大。二成分では同行・同列を除き、対角支持の二次曲線を有限点と無限遠点で照合した。三成分の負一比では $(4u^2-1)g(8gu^3-1)$、原始四乗根では $AD((A+D)^2+(1-i)A)$ を用い、それ以外の比では射影直線の四つの除外式と分母 $N$ を検査する。補助二重被覆の根の選択と正規化された同型類の一致を区別した。

四成分では自己対合が零のとき $fr+ko=0$ により三成分の枝は生じない。負一固有値比では $(X^2,B/X)$ が同型の完全不変量、その他では二次式 $\Phi$ の消滅を判定し、先頭係数が零の枝と重根の三条件を含む。交差対合だけが零で混合比が負一ならば、原始内部係数の双曲線の固定二点、原始固有値比の例外面、共鳴と残る二次曲線の $q=0,\infty$ の安定化群を照合した。両対合が非零の釣り合い層は、負一比、原始比で二共鳴が合流する曲面の有限部と無限遠、例外射影 $J J'=0$、通常射影の混合比一・原始比・単一平方・両平方に分けた。例外射影では平方根 $Y=0$ のまま四平面の下界を別の小行列式で確認する。単一平方と等平方の各除外グラフ、二成長点が重なる場合は上記の検算に従う。各正則域で用いる十分性は四平面での全次数の右 colon または明示正規拡大であり、非正則側では元の全関係を用いた各次数の下界を特殊化する。[十九表の索引](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_EVEN_ISOTROPIC_FINAL.tex)・[両対合の終端](proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_ALL_ORDINARY.tex)

混合階数五の76件（`code/verify_scalar_minus_zero_rank_five_*.py`）を repo ルートから登録環境の Python と Singular で個別に再実行し、全て最終出力まで合格した。この76件には先に挙げた単固有値・二固有値混合の12件と、通常射影の固定例を追加した検証器も含む。四固有線の開閉境界とは別の検算である。

四単根の符号不変部分では、三つの相補対ブロックの必要階数と、十分性を与える二元部分環の組を分けた。十分配置がない場合の $10^3$ チャートの非空候補は二段の単項式経路を強制する。零辺で残る非中心対称の二類は $3w^2-3w+1=0,h=\pm w$ で区別し、三元正則代数からの Ore 拡大で十分性を得る。中心対称の四辺二周期では四次体の八表示が二軌道になり、全自己同型群は各々二次元トーラスである。四辺の非中心対称な残余排除では、法41の $(3,25)$ の Jacobian 33 による Hensel 持上げと、有理数上の局所化商の次元112・定義式の既約次数112を組み合わせる必要がある。これで得た商は体なので一つの非零小行列式で全共役点を排除できる。五辺では45次の平方自由多項式とその移動の良還元で異なる根を分離し、28次体の消去と三つの四次体の個別の元三十六式で全ファイバーを排除した。[四辺の射影](proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_PROJECTION.tex)・[五辺の証明](proofs/SCALAR_MINUS_ZERO_SIMPLE_FIVE_BINARY_COMPLETE.tex)

非スカラー位数四の四単根は三種の支持（132、52、598マスク）の階数と終端の四トーラス・28類を照合した。二重平面の十行は (FB2) の元収縮の小行列式と重なりを含む。位数八の二重平面十二行と混合・奇の四単根について登録検証が合格した。三重平面の帰着・拡大・軌道・Jordan の四検証も合格。残る非スカラー行の証明への接続は引き続き点検する。

### 四乗根の二平面と八乗根の重複固有値

位数四の $(i,i,-i,-i)$ では純項の有無と偶・混合階数を分けた。一純項の標準化、両純項の反対旗・対角旗、混合階数二で $K=0$ の十配置、接線・割線の全境界を照合した。非交換割線の一般域 $z^8\ne1$ は二重被覆上の非座標イデアルで Koszul 性を得る。共鳴する $z=\pm1$ の最後の曲線では $r^2=(t-\sqrt2)/(t+\sqrt2)$ で $r(r^4-1)\ne0$ が $t\ne0,t^2\ne2$ を覆う。最大階数小行列式のイデアルに $(r(r^4-1))^{64}$ が入るので、表のコロン等式は全閉点で成立する。三重固有値 $\pm i$ の純成分の最高次数が三の枝では、等方端は $z^2$ だけを課した二元商の指数増大で排除される。非等方端では左右の一次乗法階数、$Z,T$ の相互零化イデアル、等方ベクトル $g$ を順に用いて六つの右イデアルの filtration が閉じる。両枝の登録検証14件（`verify_semisimple_fourth_root_two_planes_*.py` の12件と `verify_semisimple_quarter_signed_hyperplane*.py` の2件）が合格した。

位数八の $(3,1)$ は元の四次トップの $t$ 収縮が $W_3(B)=kf$ を覆い、六関係は $t$ の左右の次数一乗法の単射性を与える。商 $B$ の正則性は任意の次数の多項式増大と Iyudu–Shkarin の三次分類による。この順序で正規拡大定理を使い、$t$ の全次数での正則性を得る。$g\ne0$ では $-a^2$ 固有空間に属する線の軌道を取り、量子の基底で $p^2=a^2,r=1$ のときは二次元ブロックの条件 $\det M=c^2$ が $M=cS$, $S\in\mathrm{SL}_2$ を与える。原典 T8 の省略を全三次係数で補った。[$(3,1)$ 正規拡大](proofs/TRIPLE31_EIGHTH_EXTENSION.tex)・[軌道と群](proofs/TRIPLE31_EIGHTH_ORBITS.tex)

位数八の $(2,2)$ では両側・片側 Jordan の成長障害の後、射影階数が二を含む場合と $(3,3)$ を区別した。前者の $D,X,L_t$、共通因子と経路型の排除、量子比と平方型の分離を照合した。後者の一般量子比 $p$ は六つの Grassmann チャートを用い、次数146以下の全135係数式に147個の相異なる整数を代入する。その恒等式で四つの三次小行列式を落とし、逆比の共通例外 $p^{16}-1=0$ は別の円分分岐で処理する。残る比 $a^2$ の通常域では一般点の次数ごとの次元下界と、四つの正規二次式の商からの上界が一致するので各零化加群は零である。双対側でも四元の正則性を示してから Koszul 性を降ろす。$\lambda=0$ が四つの $\mathcal T_a$ に一致すること、$\lambda=1$ の階数落ちと $3\pm2\sqrt2$ の四次次元36を区別した。[一般の量子比](proofs/QUANTUM_GENERAL33.tex)・[通常域と二例外](proofs/QUANTUM_I33_REGULAR.tex)・[二平面の終端](proofs/REPEATED22_COMPLETE.tex)

### 無限遠の証明書を空の環境から再生成する

量子比 $a^2$ の $\lambda=\infty$ に対する既存の検証器は、一次式を部分空間と点に分けた現行の共通関数に旧引数を渡し、十四の照合の前に停止した。元の八一次式とマスク表から各行空間と対応する列ベクトルを構成し、全空間マスク15を渡すよう呼出側を修復した。共通関数が各次数で包含と次元を、有理係数体 $\mathbb Q[a]/(a^4+1)$ 上の単元小行列式で調べる。法41の値はピボット選択にだけ用いる。同じコードで既存の十四のコロン等式を全て復元した。

同一ホストの新規 Python 3.12.14 仮想環境で、保存済み証明書を入力せずに $\lambda=-1,\infty$ の両方を再生成した。再現にはリポジトリの `requirements.txt` と `code/` 内の八つの Python ファイルだけを用いる。以下は repo ルートから実行する Bash の例。出力の `certificates/` は初めは空である。

```bash
replay_dir=$(mktemp -d)
mkdir -p "$replay_dir"/{code,certificates}
cp requirements.txt "$replay_dir/"
cp code/{apolar_filtration,apolar_linear_filtration,verify_clifford_ore_repeated,verify_double_jordan22,verify_fe_repeated_isomorphism,verify_resonance22,verify_quantum_i33_minus_one,verify_quantum_i33_infinity}.py "$replay_dir/code/"
(
  cd "$replay_dir" || exit 1
  python3 -m venv .venv &&
  .venv/bin/python -m pip install -r requirements.txt &&
  .venv/bin/python code/verify_quantum_i33_minus_one.py &&
  .venv/bin/python code/verify_quantum_i33_infinity.py &&
  sha256sum certificates/*.json
)
```

二つの出力を固定版と比較した。$\lambda=-1$ は七つのコロン等式で SHA-256 は `3e4493883d1517999f46ad5d0c5013afd59452b32f6f06c267b314d9f411e09a`、無限遠は十四のコロン等式で `8cfd81772726c41c38faa6877c23fe5316bc022f53181d3e8e31f15871bc5cd3`。両者ともバイト一致し、既存の判定と証明書を維持できた。

### 七十四参照行から証明への対応

[CSV](CLASSIFICATION_ATLAS.csv) の行を固定した原始根で数える。行数は同型類数と異なる。六関係を得た後は、関係を保つ可逆行列でのみ twist を行い、(GA3) で最終六平面を比較する。小さい位数の基底で標識を忘れたことによる重複もこの比較に入る。[全体定理](proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)

| 位数・行数 | 係数の十分性と境界を確認した先 |
|---|---|
| 1・1 | CY の交換子数で分ける。零本では七射影の最後の十二辺支持まで、一本では対称階数四の16射影、二本では七射影、三本では等方両型と外積各階数、四本以上では残る型の正則性・群までを下記に記録した。[統合](proofs/CY_COMPLETE.tex) |
| 2・4 | 符号の固有空間の次元で三行と負恒等一行。三対一の両向きと二対二は固有平面に付く標識とその同型を用いる。負恒等では交換子次元、混合階数、Jordan 型で覆う。混合階数五の19相補表、六の重根四配置と四単根の支持を含む。[負恒等の表](proofs/SCALAR_MINUS_TERMINAL_COVER.tex) |
| 4・16 | スカラー2、三対一2、二対二1、二対一対一10、四単純1。反対代数を取る二行は左右を入れ替える。二重平面の共鳴曲線では二重被覆上の単元イデアルを用いる。四単純では四つのトーラスと28孤立類の六関係と対角安定化群を照合した。[スカラー](proofs/SCALAR_QUARTER_ALL_BASES_COMPLETE.tex)・[二平面](proofs/SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_COMPLETE.tex)・[四単純](proofs/SEMISIMPLE_FOURTH_ROOT_SIMPLE.tex) |
| 8・27 | 三対一4、二対二2、二対一対一12、四単純9。二対一対一の均衡型は内在的な平面と二直線を保つので逆 twist が同型も運ぶ。四単純の奇数型の九表示では各先頭列区間の必要階数を全閉値で検査する。第十表示では平面内の二つの平方関係を反交換関係に移す。四つの三次収縮が独立なので、二十標準語が基底となり全三次重なりが解消する。残る孤立二例は双対の九つのコロン等式による。混合偶奇の全十五表示では重みを選び同じ三次の判定を適用する。[27行の接続](proofs/SEMISIMPLE_EIGHTH_ROOT_BINARY_PLANE_COMPLETE.tex)・[奇数型](proofs/SEMISIMPLE_EIGHTH_ROOT_ODD_COMPLETE.tex)・[混合型](proofs/SEMISIMPLE_EIGHTH_ROOT_MIXED_COMPLETE.tex) |
| 16・26 | 四単純2、重複平面24。高階数は元の三生成元の関係を保つ Ore 表示を使う。低階数ではトップに一回だけ現れる文字で収縮し、三次の左右の関係空間が一致することを要する。位数を下げる対角作用の四乗と元のトップを保つ条件を多重次数ごとに照合した。[四単純](proofs/SEMISIMPLE_DIRECT323_SIMPLE_ORDER16.tex)・[一文字収縮](proofs/SEMISIMPLE_DIRECT324_SINGLE_LETTER_ORE.tex)・[重複平面](proofs/SEMISIMPLE_DIRECT325_REPEATED_ORDER16.tex) |

登録コマンドは、全体定理保存時の `SEMISIMPLE-ATLAS-003.validation_commands` と現行の927配列を引数・順序ごとに比較して同一である。

初版の全体定理（コミット `2e3e56a7`）で C-GLOBAL から到達した主張台帳の項目は707。公表点検で二被約点の釣り合い型に第二形式の依存を明示した結果、第471版の推移閉包は740項目となった。追加33項目には第二形式の両軸、判別曲線、同時曲面の全閉値と標準表示が含まれる。現行一覧に未登録な参照・循環・記録済みの未解決 issue は見つからなかった。740項目の evidence が直接指定する重複を除いた2,715パスは、本体 Git の追跡ファイル2,714件と、追跡ファイルを含む既存ディレクトリ `research/experiments/checkpoint_5950` である。この件数は台帳上の接続・保存場所の確認である。各閉値に及ぶ理由には上記の証明と局所化の検算を用いた。個別台帳の監査ラベルは477件が `internally_reviewed`、263件が `pending` で、分類表全体の今回の点検を根拠に各補題へ一括してラベルを付けていない。

**負恒等の最後の支持。** 中心対称では全支持から符号不変族と二周期の二類が残る。非中心対称では、三文字係数の有無を分け、零辺の二類、四辺の二周期、四辺と五辺の残余排除を元スペクトルに戻して確認した。六辺九矢では欠矢が三角形の配置で、正規化の際に使う対角倍率と共通倍率の文字数行列の行列式は絶対値三である。この共通倍率は二つの対角ブロックの必要条件だけに作用する。代数閉体上で倍率を取った後、必要な二つの六行三列行列の最大小行列式が、スペクトルの開条件と消去係数を反転した環で単位イデアルを生成する。十矢の二支持、十一矢の一支持では、欠矢の始点が特異な場合にも星と対面の条件を課した。[九矢](proofs/SCALAR_MINUS_ZERO_SIMPLE_SIX_BINARY_CYCLE.tex)・[十矢](proofs/SCALAR_MINUS_ZERO_SIMPLE_TEN_COMPLETE.tex)・[十一矢](proofs/SCALAR_MINUS_ZERO_SIMPLE_ELEVEN_COMPLETE.tex)

十二矢では重心直線と二次曲線で例外多項式を分けた。重心直線の次数2と48の各既約体では同じ65列の行列に対し、良い素数61と59でそれぞれ階数65を得る。非零小行列式は各数体の全埋め込みに移る。階数一の核を持つ枝は別に飽和し、二次曲線に残る二つの四次ファイバーでは、元表示の次数六がともに86となる。必要値84との不一致で排除できる。四単根に属する `code/verify_scalar_minus_zero_simple_*.py` は36本（冒頭の十二矢4本を含む）を個別に実行して合格した。[重心直線の階数低下](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_DROP.tex)・[最後の二次曲線](proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_ONE_CONIC.tex)

**非スカラーの同型と安定化群。** 位数四の二平面・三重平面の14本に加え、位数八の二平面に使う36本の異なる検証器で、射影階数二の旗、三の六チャート、円分例外と無限遠を照合した。例えば反復 Clifford/Ore 族の同型で、倍率と逆数が作用するパラメータの不変式は $t^3+a^2/t^3$ であり、二次方程式の重根 $t^6=a^2$ で安定化群が増える。四平方根を取る基底変更だけから通常同型は結論しない。相反二平面、F/E、Clifford/Ore、Q と V の各同型を扱う五つの検証器も個別に合格した。[反復 Clifford/Ore](proofs/CLIFFORD_ORE_REPEATED.tex)・[二平面の統合](proofs/REPEATED22_COMPLETE.tex)

### 七位相の495行を非公開Releaseから選択取得する

as4 の新しい作業コピーで、非公開 as4-data を読める GitHub CLI 認証を使う。交代行列の gzip と、比較対象の正規化係数四片を固定 Release から復元する。小さい split manifest と計算コードは本体にある。結合 gzip の SHA-256 は `865eaf3e4cd38f9460e17ef7a51d1389f957327774850a054984c4f14fe9bb10`、解凍内容は `e58c7a14d74f86861733bfa8eb1bca53080035b1b0f82a2751118c72c5b8c8e8`、元行列を含む別 gzip は `0fc02f9db23fccea74cc7eec64e2cc7602063d63596ffc09390b508104e20ac3`。移管前の出典コミットは `e9846e2364e0336beb5df29ee9ed06415afa66a8`。

```sh
make setup
python3 scripts/assets.py fetch --profile first-i-pf495
.venv/bin/python code/verify_first_I_quadratic_parent_pfaffian_rows.py
```

処理の上限は従来どおりアドレス空間2 GiB、全体600秒、各段120秒である。

個別の証拠を探すときは、[表の行](CLASSIFICATION_ATLAS.csv)から証明ファイルを開き、対応する [主張台帳](CLAIMS.json) の `dependencies` と `evidence` にある元入力・検証器を取る。元の照合式には単元にした因子と対象の係数体を含む。例えば第一形式の一般二重根では、`research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json` が564入力を固定し、`archive_sources` が再構成段階に投入するファイルを指定する。三つの一次条件には別の `..._double_cubic_generic_three_linear_necessity.json` が514入力を固定する。ここでは $k=r^3,\tau=T^2$ の二変数関数体で所属を確認する。特殊化には正則枠、または個別の曲線・例外点の証明を用い、関数体での恒等式だけから全閉値には移さない。実行する Python 依存は本体の `requirements.txt`、Singular・C++ のシステム依存は[環境記録](audits/LOCAL_SINGULAR_SETUP.md)と上の E の項にある。

公表時に取得可能にする証拠は、(i) 74行の CSV、対応する証明・計算コードと環境、(ii) 終端ごとの元関係または元行列、局所化因子と判定に用いた固定証明書、(iii) 原係数の再構成に使う `research_inputs/`・`research/experiments/` 内の指定入力と分割 manifest・全片である。具体的な対象は各証明の節と本記録の対応する検証器で特定できる。例として CY 四単点の次数124終結式は三差の JSON、第一形式の二次親は上記15ファイル、位数八の二境界は直前の八モジュールから追試できる。作者・共同研究者が配布範囲を承認する際には、本体を読めない読者にもこれらの依存が一緒に届く手段を決める。現候補が固定する外部入力は as4-data の非公開 Release と本体 lock で取得できる。共同研究者個人の読取権限と将来の一般読者向け配布は未確認である。

### 復元の具体例と固定データの追加検算

共同研究者用の三例では、可換多項式環に $G=I+E_{01}$ を用いた復元の第一関係を $x_0x_1-x_1x_0-x_0^2/4$ と得た。全六関係の階数は6、$I+2E_{01}$ との共役行列は $\operatorname{diag}(2,1,1,1)$ で、両方の関係空間を運ぶ。単冪を固定する可逆行列の次元は16から10になる。もう一つの閉値例では、二平面の量子比 $a^2$ の $\lambda=-1,\infty$ が許容される一方、$3\pm2\sqrt2$ では次数4が36である。[可換例からの構成と全同型、閉値の取り方](CLASSIFICATION.md)

[有限三次被覆の検証器](../code/verify_finite_cubic_descent.py)を通常実行し、巡回基底の行列式 $-2500x^2y^2/81$、元二次式との1,170個の係数恒等式、誤った入力の棄却を再現した。[非Koszul例の検証器](../code/verify_frobenius_witness.py)の `--full-tor` では、41項のサイクルと52項のコサイクルの対合値が $-32$ となった。有理数体上の四つのバー微分の階数は $0,56,568,966$、$\dim\operatorname{Tor}_{4,5}=2$ である。標数2以外での非消滅には整数の対合値を使う。


## 指定した四次元 AS 正則代数の全体分類（第471版）

    .venv/bin/python code/verify_global_classification_atlas.py
    .venv/bin/python code/verify_cy_complete.py
    .venv/bin/python code/verify_finite_unipotent_atlas.py
    .venv/bin/python code/verify_unipotent_untwist.py
    .venv/bin/python code/verify_semisimple_direct321_bounded_spectra.py
    .venv/bin/python code/verify_semisimple_direct327_two_primary_components.py
    .venv/bin/python code/verify_semisimple_seven_base_spectra.py
    .venv/bin/python code/verify_semisimple_direct345_secant_surface.py
    .venv/bin/python code/verify_scalar_minus_terminal_cover.py

七十四の向き付き参照行を元のスペクトル証明書から照合し、降下長と通常・単冪twistを検算した。既存の被覆、CY、二対二対合、解除、中央化群の検証も実行した。 方針6頁・関連抜粋162頁・主原稿全体2510頁を各二回組版し、最終主原稿の未解決参照・重複ラベルなし。旧926件を順序通り保持。927件全件の一括再実行・外部査読・形式検証は未実施。

終端の追加検算（10件、全て合格）

    .venv/bin/python code/verify_scalar_quarter_empty_base_syzygy_endomorphism.py
    .venv/bin/python code/verify_semisimple_direct323_simple_order16.py
    .venv/bin/python code/verify_semisimple_direct325_repeated_order16.py
    .venv/bin/python code/verify_semisimple_direct337_negative_hyperplane_complete.py
    .venv/bin/python code/verify_semisimple_direct338_positive_hyperplane_complete.py
    .venv/bin/python code/verify_semisimple_eighth_root_binary_plane.py
    .venv/bin/python code/verify_semisimple_fourth_root_binary_plane.py
    .venv/bin/python code/verify_semisimple_fourth_root_simple.py
    .venv/bin/python code/verify_semisimple_fourth_root_two_planes_last_resonance.py
    .venv/bin/python code/verify_semisimple_quarter_signed_hyperplane_bases.py

C-GLOBAL から到達する707の台帳項目で、未登録の依存・循環・証明が未記載の項目がないことも確認した。これは証明内容の独立査読と区別する。旧327件の再実行時に資源不足または時間切れの5件があった記録を保持する。今回、C2/F38 の保存済み証明書について分割5片と連結 gzip、解凍内容の SHA-256 を照合した。原係数からの巨大計算は再実行していない。


## 負恒等の全基底の終端表（第470版）

    .venv/bin/python code/verify_scalar_minus_terminal_cover.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open_two_squares.py

四次元の異なる固有値ごとの全分割について交代行列から対称行列への写像を生成し、階数公式と全十四型を照合した。終端の証明参照、直前の全特殊係数の射影、混合階数五の依存を確認した。 研究方針6頁・関連抜粋160頁を各二回組版。旧925件を順序通り保持。全926件一括・主原稿全体の組版・外部査読は未実施。


## 六辺十二矢の全特殊係数の決着（第469版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_required.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_two_invertible.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_conic.py

階数一の核上の四行の行列式、全閉点で消えない核方向、九式の飽和商の長さ36と導関数一致の所属を有理数上で再生成した。二つの八次体で次数六の次元も再計算した。 研究方針6頁・関連抜粋159頁を各二回組版。旧924件を順序通り保持。全925件一括・主原稿全体の組版・外部査読は未実施。


## 十二矢の平坦点に必要な階数一の星（第468版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_required.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_two_invertible.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_two_cover.py

四頂点のトレースと逆行列のブロックから二十一個の主イデアルを再生成し、七つの和の飽和がすべて単位イデアルとなることを有理数係数で検算した。 研究方針6頁・関連抜粋158頁を各二回組版。旧923件を順序通り保持。全924件一括・主原稿全体の組版・外部査読は未実施。


## 十二矢の平坦点における可逆な星の個数（第467版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_two_invertible.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_conic.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_two_cover.py

トレース二式と三つの必要式を再生成し、両枝の終結式の最大公約数と四次体上の開条件の消滅を検算した。 研究方針6頁・関連抜粋157頁を各二回組版。旧922件を順序通り保持。全923件一括・主原稿全体の組版・外部査読は未実施。


## 三つの階数一の星の排除と階数二による被覆（第466版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_two_cover.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_conic.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_centroid_complete.py

階数一の三頂点から十八行十列を作り、三つの十次小行列式と各六置換を再生成した。全十八式の有理数係数の飽和イデアルが単位イデアルであることを検算した。 研究方針6頁・関連抜粋156頁・主原稿全体2503頁を二回ずつ組版。主原稿の未解決参照なし。旧921件を順序通り保持。全922件一括再実行・外部査読は未実施。


## 十二矢の階数一と導関数一致曲線の全平坦点（第465版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_conic.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_centroid.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_spectral.py

導関数一致曲線で五個の既約因子を再生し、各体で開条件を飽和して全解を比較した。二つの八次体上で元の三十六式と全非零条件を復元し、六関係に戻して次数六の商次元86を検算した。 研究方針6頁・関連抜粋155頁・主原稿全体2503頁を二回ずつ組版。主原稿の未解決参照なし。旧920件を順序通り保持。全921件一括再実行・外部査読は未実施。


## 四根中に重心を含む十二矢スペクトルの全排除（第464版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_centroid_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_centroid.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_drop.py

重心直線上の百十一行四十五列から五つの既約因子を再生成し、頂点変更・可逆な星の導関数の最大公約数と、残る二次体での開条件の所属を有理数上で検算した。 研究方針6頁・関連抜粋154頁・主原稿全体2502頁を二回ずつ組版。主原稿の未解決参照なし。旧919件を順序通り保持。全920件一括再実行・外部査読は未実施。


## 重心を含む十二矢の階数一の全排除（第463版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_centroid.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_spectral.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_drop.py

階数一の四つの行列式の全因子を確かめ、二本の直線の各百六十八行四十六列を有理数上で射影した。七個と五個の二次因子に対し、指定非零成分の剰余が零になることを各数体上で検算した。 研究方針6頁・関連抜粋154頁を二回ずつ組版。旧918件を順序通り保持。全919件一括・主原稿全体の組版・外部査読は未実施。


## 十二矢の階数低下と重心頂点の全排除（第462版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_drop.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_dense_spectral.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_ten_singular_sources.py

重心外の二次曲線上で四十五行十六列の消滅イデアルを飽和し、二つの例外二次体を直接検査した。重心直線上では辞書式基底の二因子を決め、両数体の百八十三行六十五列が全列階数であることを確認した。 研究方針6頁・関連抜粋153頁・主原稿全体2500頁を二回ずつ組版。主原稿の未解決参照なし。旧917件を順序通り保持。全918件一括再実行・外部査読は未実施。


## 全十二矢支持における一般スペクトルの排除（第461版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_rank_one_spectral.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_twelve_dense_spectral.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_eleven_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_ten_singular_sources.py

階数一の有理的無限遠解と45/46列階数、階数低下時の二つの形の係数とスペクトル二次式の有理数上の所属、階数四の111行45列の試験階数35、四点の切断商次元5・3・1・1を再生成して検算した。 研究方針6頁・関連抜粋152頁・主原稿全体2499頁を二回ずつ組版。主原稿の未解決参照なし。旧915件を順序通り保持。全917件一括再実行・外部査読は未実施。


## 六辺十一矢の全排除と十二矢の核（第460版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_eleven_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_ten_singular_sources.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_ten_invertible_sources.py

二つの局所行列式の排他性、重心直線と第八円分体の全ファイバー、残るスペクトルへの二つの必要式、対面三角形の十六式の有理数上の飽和、十二矢の核の二成分の場合を検算した。 方針6頁・抜粋150頁・主原稿全体2497頁を二回ずつ組版し、主原稿に未解決参照がないことを確認。旧914件を順序通り保持。全915件一括再実行・外部査読は未実施。


## 六辺十矢二支持の全特殊係数での排除（第459版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_ten_invertible_sources.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_ten_singular_sources.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_singular_stars.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_six_binary_ten_spectral.py

二始点のトレース・28行と22行の三列式・五列の余因子・三配置の有理数上の行加群射影・重心直線の全ファイバーの単位イデアルを検算した。 方針6頁・関連証明抜粋149頁・主原稿全体2496頁を二回ずつ組版し、主原稿の未解決参照がないことを確認。旧912件を順序通り保持。全914件一括再実行・外部査読は未実施。


## 六辺四支持を覆う特異な星と平坦復元（第458版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_singular_stars.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_six_binary_ten_spectral.py
    .venv/bin/python code/verify_scalar_minus_zero_cyclic_parent_discriminants.py

全四頂点の相補主小行列の倍率、三つの階数二標準形の核と小行列式、元の三十六式との恒等式、解のない場合と指定非零座標が消える場合を含む復元判定を検算した。 方針と関連証明抜粋を組版。旧911件を順序通り保持。全912件一括・主原稿全体の組版・外部査読は未実施。


## 六辺十矢二支持のスペクトル終結式（第457版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_six_binary_ten_spectral.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_six_binary_cycle.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_five_binary_complete.py

両側の7行4列ブロック、54行22列および176行56列の行列、小行列式の普遍的指数上下界と法32003での終結式の非消滅を確認した。 方針と関連証明抜粋を組版。旧910件を順序通り保持。全911件一括・主原稿全体の組版・外部査読は未実施。


## 六辺で欠矢が有向三角形となる場合の排除（第456版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_six_binary_cycle.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_five_binary_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_dense_spectral_reduction.py

内側三矢の規格化、六つの対角係数の非消滅、および二つの6行3列行列の40小行列式の有理数上の正確な標準基底と飽和による単位イデアルを確認した。 方針と関連証明抜粋を組版。旧909件を順序通り保持。全910件一括・主原稿全体の組版・外部査読は未実施。


## 四単根の五辺全域の排除（第455版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_five_binary_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_dense_spectral_reduction.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_projection.py

内向き四矢の規格化、五行六列の余因子の二式、次数45の平方自由な座標多項式、各数体での特殊化を再現した。 方針・関連証明抜粋・主原稿全体を組版。主原稿2490頁で未解決の相互参照と再実行警告なし。旧908件を順序通り保持。全909件一括・外部査読は未実施。


## 非中心対称五辺の有限スペクトルと六辺五支持（第454版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_dense_spectral_reduction.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_projection.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_five_six_binary.py

九矢以上の61支持のうち46支持を標数零の単位イデアルで排除。五辺の核の飽和で得た次数18の既約式、法41の点での階数195、選択した195行の次数和857を確認した。 方針と関連証明抜粋を組版。旧907件を順序通り保持。全908件一括・主原稿全体の組版・外部査読は未実施。


## 非中心対称四辺の全特殊係数を含む分類（第453版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_projection.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_centered_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_five_six_binary.py

二つの加群射影の飽和、次数十八の二式から得る長さ112の有限スキームと終結式の既約分解、法41の滑らかな点での142行110列の列階数を再現。 方針・関連証明抜粋・主原稿全体を組版。主原稿2488頁で未解決の相互参照と再実行警告なし。旧906件を順序通り保持。全907件一括・外部査読は未実施。


## 四単根の中心対称スペクトルの完全分類（第452版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_centered_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_five_six_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_five_six_binary_curves.py

1034行596列の次数五以下の指標成分を有理多項式環上で二回消去。例外多項式次数375・225から中心対称の置換により二次式を得て、その全ファイバーの単位イデアルと非中心対称四辺の番号76の排除を検証した。 方針・関連証明抜粋・主原稿全体を組版。主原稿2487頁で未解決の相互参照と再実行警告なし。旧905件を順序通り保持。全906件一括・外部査読は未実施。


## 中心対称五辺の排除と六辺十二矢への帰着（第451版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_five_six_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_five_six_binary_curves.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_supports.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_curves.py

四辺の追加七支持、中心対称五辺433支持・六辺161支持のうち159個の単位イデアルと十矢の二曲線、非中心対称五・六辺の八矢以下158支持を点検。曲線・曲面の関数体と四次体拡大で関係行列の階数を再計算した。 方針・関連証明抜粋・主原稿全体を組版。主原稿2486頁で未解決の相互参照と再実行警告なし。旧903件を順序通り保持。全905件一括・外部査読は未実施。


## 四辺の中心対称全域と非中心対称の八矢以下（第450版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_supports.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_curves.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_paired_cycles.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_three_binary_complete.py

四辺の支持を再構成し、中心対称397支持と非中心対称110支持の排除を検証した。二周期の固有値に関する六終結式、三つの個別支持の飽和イデアル、両符号を含む曲線の関数体および四次体上の次元を再計算した。 方針と関連証明抜粋を組版。旧901件を順序通り保持。第450版主原稿全体を二回組版し、2484頁、未解決の相互参照と再実行警告なし。全903件一括・外部査読は未実施。


## 四単根の二文字交互係数が三辺以下の全分類と四辺の二周期（第449版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_three_binary_complete.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_four_binary_paired_cycles.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_three_binary_dense.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_centered_three_binary.py

固有線の置換から単元係数の消去、一次式の最大小行列式、スペクトルへの射影、剰余体での最大公約式と残余二ファイバーの単位イデアルを再計算した。四辺の八表示では元の三十六式、二平面の混合関係の階数、PBW の次数三判定、Frobenius 縮約の階数、四元群の同型軌道を確認した。 方針・関連証明抜粋・主原稿全体を組版。主原稿は2483頁。未解決の相互参照と相互参照再実行の警告は出なかった。 旧899件を順序通り保持。全901件一括・外部査読は未実施。


## 四単根の三辺支持の三角形完結と三つの残余（第448版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_three_binary_dense.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_one_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_two_binary.py

残余十六支持のうち十三支持で単元係数の消去・小行列式・終結式・特殊ファイバーのイデアル包含を再計算し、三支持だけを残した。 方針・関連証明抜粋・主原稿全体を組版。主原稿は2481頁。未解決の相互参照と相互参照再実行の警告は出なかった。 旧898件を順序通り保持。全899件一括・外部査読は未実施。


## 四単根の三辺支持の中心対称全域と非中心対称の十六支持（第447版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_centered_three_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_noncentral_three_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_no_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_centered_no_binary.py

全396代表を列挙し380支持を判定。六矢の極限からの持上げの線形階数、平坦化の五表示と全二十の符号・支持配置での次数三成分を元の式から検査した。 方針・関連証明抜粋・主原稿全体を組版した。主原稿は二回目で2480頁、頁参照に再実行の指示がある。旧896件を順序通り保持。全898件一括・外部査読は未実施。


## 四単根の二文字交互係数が二辺だけの全点（第446版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_two_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_one_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_star_triangle.py

全254支持代表を検査。互いに素な二辺の十二矢支持で係数行列の十次小行列式と二変数終結式を再計算し、残る二表示の全八符号・矢支持配置で元の次数三成分を計算した。 方針と関連証明抜粋を組版。旧895件を順序通り保持。全896件一括・主原稿全体の組版・外部査読は未実施。


## 四単根の二文字交互係数が一辺だけの全点（第445版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_one_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_centered_no_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_star_triangle.py

非中心対称25支持、中心対称の二配置41・40支持を検査し、残る三支持の全符号について元の六関係から次数三成分の次元を求めた。 方針と関連証明抜粋を組版。旧894件を順序通り保持。全895件一括・主原稿全体の組版・外部査読は未実施。


## 中心対称スペクトルの二文字交互項零の全点（第444版）

    .venv/bin/python code/verify_scalar_minus_zero_simple_centered_no_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_no_binary.py
    .venv/bin/python code/verify_scalar_minus_zero_simple_star_triangle.py

全4096矢支持から116代表を取り、89を単元、26を有理数上の標準基底で排除した。残る二表示で元の六関係から次数三成分の次元22を確認した。 方針と関連証明抜粋を組版。旧893件を順序通り保持。全894件一括・主原稿全体の組版・外部査読は未実施。


## 両平方の全二次曲線と零交換子・混合階数五の全分類（第443版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open_two_squares.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open_single_square.py

三つの不定元の上で十二の階数と四つのコロン、四断面での連結と指数成長を検証し、無限遠を交換で有限点に照合した。 方針と関連証明抜粋を組版。旧892件を順序通り保持。全893件一括・主原稿全体の組版・外部査読は未実施。


## 単一平方の両対合非零の全二次曲線（第442版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open_single_square.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final.py

全許容基底における十二の階数を小行列式で保証し、二つの有限断面と無限遠で左右の核と連結の次元を検証した。 方針と関連証明抜粋を組版。旧891件を順序通り保持。全892件一括・主原稿全体の組版・外部査読は未実施。


## 二固有値混合型の両対合非零で j=0 の全点（第441版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open_zero_j.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final.py

元の六列に対し両方の表で十二の小行列式が単元となり、二つのテンソルと四つのコロンの包含が全点で成立することを検証した。 方針と関連証明抜粋を組版。旧890件を順序通り保持。全891件一括・主原稿全体の組版・外部査読は未実施。


## 自己対合非零で交差対合零の全曲面（第440版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_axis_final.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_axis.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final.py

曲面全体の逆座標、二つのテンソルの単元行列式、十二の階数と四つの包含を元の関係から検証した。 方針と関連証明抜粋を組版。旧889件を順序通り保持。全890件一括・主原稿全体の組版・外部査読は未実施。


## 二固有値混合型の自己対合零の二表（第439版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary_final.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

交わる二平面の左右核、全係数の十二階数と四つの包含を元の六関係から確認した。 方針と関連証明抜粋を組版。旧888件を順序通り保持。全889件一括・主原稿全体の組版・外部査読は未実施。


## 偶次数等方二族と重複固有面の十九表（第438版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even_isotropic_final.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even_isotropic.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

二族の点と平面の十二階数を単元小行列式または互いに素な二因子で保証し、四つの交換による係数変換を原表示で確認した。 方針と関連証明抜粋を組版。旧887件を順序通り保持。全888件一括・主原稿全体の組版・外部査読は未実施。


## 通常射影の全点と四成分両対合非零の場合の分類（第437版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_all_ordinary.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_base_open.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_elliptic_flags.py

点の傾きのノルム、二つの固有平面の小行列式、二つの混合平面の持ち上げた列の階数を記号計算で確認した。 方針と関連証明抜粋を組版。旧886件を順序通り保持。全887件一括・主原稿全体の組版・外部査読は未実施。


## 明示基底開集合上の全正則点（第436版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_base_open.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_elliptic_flags.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_rational_base.py

二つの平面の既知の根での階数四と、具体的な基底で指定した八組の斉次小行列式が張る空間の次元を二次体上で確認した。 方針と関連証明抜粋を組版。旧885件を順序通り保持。全886件一括・主原稿全体の組版・外部査読は未実施。


## 楕円被覆の指数成長二次式と稠密正則開集合（第435版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_elliptic_flags.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_rational_base.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal_squares_ranks.py

第二対の根で階数二の連結を確認し、二次式の判別式・両終結式・二つの階数一係数・四平面の包含・具体的二次体上の全十二階数を確認した。 方針と関連証明抜粋を組版。旧884件を順序通り保持。全885件一括・主原稿全体の組版・外部査読は未実施。


## 通常射影の有理基底と二つの成長点（第434版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_rational_base.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_regular.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal_squares.py

基底の逆写像・平方条件・楕円被覆の斉次判別式と終結式・第一対の左右小行列式・二つの指数成長グラフ・両平面の純混合ブロックを検算した。 方針と関連証明抜粋を組版。旧883件を順序通り保持。全884件一括・主原稿全体の組版・外部査読は未実施。


## 等しい非零平方の全正則点（第433版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal_squares.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal_squares_ranks.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_two_squares_cover.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_single_square.py

三つの除外点の終結式・各グラフの二次元連結または階数二連結・全十二階数の指定小行列式と終結式・次数付き交換を確認した。 方針と関連証明抜粋を組版。旧881件を順序通り保持。全883件一括・主原稿全体の組版・外部査読は未実施。


## 通常射影の両平方非零候補と傾き曲線の種数（第432版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_two_squares_cover.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_torus.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_conics.py

二表示の双方向の係数式・平方条件と傾き・二次式の判別式と終結式・共通根をもつ両特殊比・符号反転と反対代数を結ぶ元の全テンソル成分を確認した。 方針と関連証明抜粋を組版。旧880件を順序通り保持。全881件一括・主原稿全体の組版・外部査読は未実施。


## 通常射影で平方が一方だけ零の全点（第431版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_single_square.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_single_square_ranks.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_torus.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal.py

基底と座標の逆写像・二重表示・純混合ブロック・四つの平面包含・三つのグラフ上の指数成長を検算し、指定小行列式の局所化で全十二階数を確認した。 方針と関連証明抜粋を組版。旧878件を順序通り保持。全880件一括・主原稿全体の組版・外部査読は未実施。


## 釣り合わない四成分の全排除（第430版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_unbalanced_final.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_unbalanced_opposite.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal.py

十三本のモニック基底・局所化における双方向のイデアル包含・階数三の標準単項式・三次特性多項式の既約性・一般点での二方向の零積と階数二の連結を確認した。 方針と関連証明抜粋を組版。旧877件を順序通り保持。全878件一括・主原稿全体の組版・外部査読は未実施。


## 釣り合わない負一固有値比の全排除（第429版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_unbalanced_opposite.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_opposite.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_negative.py

五行五列の残差の四ブロックを照合し、一般基底・二例外・混合比一の四つのイデアル所属と全分母を検証。両根の復元と指数成長を元の関係で確認した。 方針と関連証明抜粋を組版。旧876件を順序通り保持。全877件一括・主原稿全体の組版・外部査読は未実施。


## 原始四乗根の通常射影の全分類（第428版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_primitive.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_primitive_ranks.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal_ranks.py

平方条件の有理化・二つのパラメータ交換、十二階数・四コロン・二つの純混合ブロック、四除外グラフの指数成長を確認した。 方針と関連証明抜粋を組版。旧874件を順序通り保持。全876件一括・主原稿全体の組版・外部査読は未実施。


## 釣り合う混合比一の全正則点（第427版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_equal_ranks.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_torus.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_pole_ranks.py

通常比・原始比の計二十四階数と四コロン、二純混合ブロック、除外グラフの指数成長、判別式・交換作用と特殊平方を検証した。 方針と関連証明抜粋を組版。旧872件を順序通り保持。全874件一括・主原稿全体の組版・外部査読は未実施。


## 通常射影の全乗法群座標と次数付き同型（第426版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_torus.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_conics.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_poles.py

二次式の平方完成と Laurent 逆写像、七係数の行・列交換との整合性、中心・積・自由座標の両作用、混合比一の二符号と通常射影全域の単元条件を確認した。 方針と関連証明抜粋を組版。旧871件を順序通り保持。全872件一括・主原稿全体の組版・外部査読は未実施。


## 非共鳴二次曲線の二つの例外射影の全分類（第425版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_poles.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_pole_ranks.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_conics.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_surface_regular.py

全十二階数と四つのコロンの包含、二つの純混合ブロック、三除外条件での連結空間による指数成長、平方零を被覆する列交換のテンソル等式を確認した。 方針と関連証明抜粋を組版。旧869件を順序通り保持。全871件一括・主原稿全体の組版・外部査読は未実施。


## 非共鳴の全平坦化候補曲線（第424版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_conics.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_squares.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_resonant.py

両表示の八生成元と元の残差の双方向のイデアル包含、特殊化分母、判別式、元の四次テンソルでの行交換を検証した。 方針と関連証明抜粋を組版。旧868件を順序通り保持。全869件一括・主原稿全体の組版・外部査読は未実施。


## 原始四乗根で合流する二共鳴面の全分類（第423版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_surface.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_surface_regular.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_squares.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_regular.py

四線形式と六小行列式の単元行列式、両符号・両チャートの十二階数と四コロン、二つの純ブロック、次数四障害と指数成長、元の二作用のうち固定比での行交換を確認した。 方針と関連証明抜粋を組版。旧866件を順序通り保持。全868件一括・主原稿全体の組版・外部査読は未実施。


## 全比の平方係数と二共鳴の非原始比での排除（第422版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_squares.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_resonant.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_opposite.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_flags.py

モーメントの全係数恒等式、元の残差との四ブロック同値、共鳴の係数復元と分母、二符号の三変数関数体上の次数四障害を検算した。 方針と関連証明抜粋を組版。旧864件を順序通り保持。全866件一括・主原稿全体の組版・外部査読は未実施。


## 両対合非零・負一比の釣り合う全直線（第421版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_opposite.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_balanced_regular.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_negative.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

二通りの分母検査付き持ち上げ、全十二階数・四コロン・二関係ブロック、関数体上の次数障害と指数成長、元のトップの二交換を確認した。 方針と関連証明抜粋を組版。旧862件を順序通り保持。全864件一括・主原稿全体の組版・外部査読は未実施。


## 両対合非零の混合比負一の全排除（第420版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_both_negative.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_flags.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_nonzero_self_zero_cross.py

旗の第三モーメントの恒等式、元の四つの線形残差、二対角残差の非零差を厳密検証した。 方針と関連証明抜粋を組版。旧861件を順序通り保持。全862件一括・主原稿全体の組版・外部査読は未実施。


## 非共鳴二次曲線の全分類と交差対合零の完結（第419版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_conic.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_regular.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_resonant.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

分母管理付きの係数イデアルの持ち上げ、両チャートの十二階数・四コロン・二純混合ブロック、二変数関数体での次数五障害と元のテンソルの二交換を検証した。 方針と関連証明抜粋を組版。旧859件を順序通り保持。全861件一括・主原稿全体の組版・外部査読は未実施。


## 二つの固有値共鳴と逆比の全排除（第418版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_resonant.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_nonzero_self_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_critical.py

各符号で元の残差の飽和による全係数復元、代入恒等式、二変数関数体での次数四までの消去を検証した。 方針と関連証明抜粋を組版。旧858件を順序通り保持。全859件一括・主原稿全体の組版・外部査読は未実施。


## 原始固有値比の例外面と四曲線（第417版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_critical.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

元の残差との両方向のイデアル等号、十二階数、四コロン、二つの余因子ブロック、四曲線の関数体上の次数障害と二固定直線を確認した。 方針と関連証明抜粋を組版。旧857件を順序通り保持。全858件一括・主原稿全体の組版・外部査読は未実施。


## 原始内部係数の非例外双曲線の全点（第416版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_nonzero_self_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

全残差の飽和消去、十二階数、四コロン、純混合テンソルと元のトップの二交換を検証した。 方針と関連証明抜粋を組版。旧856件を順序通り保持。全857件一括・主原稿全体の組版・外部査読は未実施。


## 自己対合非零・交差対合零の負一比の全分類（第415版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_negative_mixed_opposite.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_nonzero_self_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_equal_mixed_growth.py

二符号について全残差を飽和消去し、六つの境界計算、十二階数、四コロン、純混合関係、元のトップの二交換を検証した。Singular は第412版と同じ設定。 方針と関連証明抜粋を組版。旧855件を順序通り保持。全856件一括・主原稿全体の組版・外部査読は未実施。


## 交差対合零で混合比正一を全排除（第414版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_equal_mixed_growth.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_nonzero_self_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_three_generic_growth.py

任意の比で二段の線形作用、全残差の二次式による消去、関数体で左右零空間と階数二の連結テンソルを元の六評価から確認した。 方針と関連証明抜粋を組版。旧854件を順序通り保持。全855件一括・主原稿全体の組版・外部査読は未実施。


## 交差対合零の混合比を正負一に限定（第413版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_nonzero_self_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_flags.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_entry.py

等方モーメントの全係数での因数分解、行交換後の第一因子上の三次ピボットと二つのCramer行列式の差を検算した。 方針と関連証明抜粋を組版。旧853件を順序通り保持。全854件一括・主原稿全体の組版・外部査読は未実施。


## 四成分の自己対合零を判定する二次式（第412版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_generic.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_generic_growth.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_resonances.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_square.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_opposite.py

正則性の検証には Singular 4（AS4_SINGULAR・PATH・既載の /tmp/as4-singular の順）を使用する。既載のSHA-256で照合したDebianパッケージを使用し、二重被覆での十二階数、四コロンと純混合テンソルを確認。除外因子上ではFLINTの多項式対で階数二の連結ブロックを検算した。 方針と関連証明抜粋を組版。旧851件を順序通り保持。全853件一括・主原稿全体の組版・外部査読は未実施。


## 四成分の等平方と四乗根比の全点（第411版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_resonances.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_square.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_cross.py

二種のパラメータ面について全十二階数・四コロン・純混合テンソルを確認し、二つの除外切断で階数二の連結ブロックを検算した。 方針と関連証明抜粋を組版。旧850件を順序通り保持。全851件一括・主原稿全体の組版・外部査読は未実施。


## 四成分の一平方零境界の全分類（第410版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_square.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_three_generic_growth.py

除外切断上の三つの核次元、余集合で二つの純混合関係、十二階数と四コロンを有理関数体と局所化上で確認した。 方針と関連証明抜粋を組版。旧849件を順序通り保持。全850件一括・主原稿全体の組版・外部査読は未実施。


## 四成分の交差対合零と全係数の同型作用（第409版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_zero_self.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

任意の交差対合で二つの交換公式を十六行十六列で確認。交差対合零では全域の十二階数、四コロン、純混合関係の行列式を検算した。 方針と関連証明抜粋を組版。旧848件を順序通り保持。全849件一括・主原稿全体の組版・外部査読は未実施。


## 負一比・自己対合零の四成分の分類（第408版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_four_zero_opposite.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_zero_self.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

元の十六行十六列で二つの交換を確認。平方係数の消える場合を含め、十二階数、四コロン包含、相補的な純混合関係を記号的に検証した。 方針と関連証明抜粋を組版。旧847件を順序通り保持。全848件一括・主原稿全体の組版・外部査読は未実施。


## 対角二成分の全正則点と同型の決定（第407版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_diagonal_regular.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_diagonal.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_three_generic_growth.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_three_generic_regular.py

有理Gauss数上で二つの垂直境界、四つの指数成長切断、有限・無限遠での全十二階数と四コロン包含、純混合テンソルを確認した。 方針と関連証明抜粋を組版。旧846件を順序通り保持。全847件一括・主原稿全体の組版・外部査読は未実施。


## 三成分の全固有値比の分類と四点の指数成長（第406版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_three_generic_growth.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_three_generic_regular.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_rank_one.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_conic_boundary.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py

二変数関数体上で四つの切断のテンソル連結を検査した。三変数局所化と無限遠表示の双方で全十二行列の小行列式イデアル、純混合関係、コロン包含を有理数上で計算した。 方針と関連証明抜粋を組版。旧844件を順序通り保持。全846件一括・主原稿全体の組版・外部査読は未実施。


## 三成分の原始四乗根の全点AS正則性と全同型（第405版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_fourth_regular.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_fourth.py

有理Gauss数上の二変数局所化で全十個の階数小行列式、純混合テンソルと四コロン包含を検査し、二境界の元の商次元を四次・七次まで計算した。 方針と関連証明抜粋を組版。旧843件を順序通り保持。全844件一括・主原稿全体の組版・外部査読は未実施。


## 三成分負一比の全点AS正則性と全同型（第404版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_koszul.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_conic_boundary.py

二変数局所化で点の左右八小行列式、平面の四小行列式、二純混合行列式、コロン包含を検証した。新除外曲線の五次元数を関数体上で計算し、別の固有値比の実在点も有理数上で確認した。 方針と関連証明抜粋を組版。旧842件を順序通り保持。全843件一括・主原稿全体の組版・外部査読は未実施。


## 三成分二次曲線の二境界の次数障害（第403版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_conic_boundary.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_entry.py

二つの二変数関数体と一つの一変数関数体で元の二次列から次数四・五までの関係の階数を消去した。 方針と関連証明抜粋を組版。旧841件を順序通り保持。全842件一括・主原稿全体の組版・外部査読は未実施。


## 負一比の三成分の全平坦化を直線に縮約（第402版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_minus_one.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_entry.py

非零内部係数の第三・第五等方条件と三列から強制される成分差、内部係数零の剰余と二符号の非零成分差を記号計算した。 方針と関連証明抜粋を組版。旧840件を順序通り保持。全841件一括・主原稿全体の組版・外部査読は未実施。


## 三成分の原始四乗根の有理曲面と境界排除（第401版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_fourth.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_entry.py

主元退化を分け、必要イデアル包含と三表の全残差を厳密に計算した。元の六関係の関数体上の四・五次を二符号で確認した。 方針と関連証明抜粋を組版。旧839件を順序通り保持。全840件一括・主原稿全体の組版・外部査読は未実施。


## 三成分の交差対合零排除と二次曲線（第400版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_three_entry.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_flags.py

第三等方条件、全係数での主元と矛盾、不変部分空間と二方向での残差、二次曲線の行列式を記号計算した。 方針と関連証明抜粋を組版。旧838件を順序通り保持。全839件一括・主原稿全体の組版・外部査読は未実施。


## 不変等方旗による自己対合非零の全係数構成（第399版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_flags.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_zero_self.py

元の曲率と対称ブロック、反シンプレクティック恒等式、任意の記号係数での二条件、既知のグラフの固有線からの全段復元と最終線形式を再計算した。 方針と関連証明抜粋を組版。旧837件を順序通り保持。全838件一括・主原稿全体の組版・外部査読は未実施。


## 三成分以上の混合対合で自己対合零の全候補（第398版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_zero_self.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_same_row.py

元の曲率残差、双曲線表示の全恒等式、例外面の分岐と全残差、除外する族の関数体での四次次元を検証した。 方針と関連証明抜粋を組版。旧836件を順序通り保持。全837件一括・主原稿全体の組版・外部査読は未実施。


## 異なる行・列の二成分と四乗根の二次曲線（第397版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_diagonal.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_same_row.py

元の残差の線形ピボット、零・負一・四乗根の各分岐、二つの原始四乗根上の全剰余と滑らかさ、一閉点の次数五までの次元を検証した。 方針と関連証明抜粋を組版。旧835件を順序通り保持。全836件一括・主原稿全体の組版・外部査読は未実施。


## 同じ固有面因子にある二混合対合の全排除（第396版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_same_row.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_single_entry.py

元の五ピボット後の残差、固有値比−1を含む全線形消去、二符号と非零自己対合の各関数体の三次次元を再計算した。 方針と関連証明抜粋を組版。旧834件を順序通り保持。全835件一括・主原稿全体の組版・外部査読は未実施。


## 同一補固有線にある二混合対合の全排除（第395版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_same_column.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_single_entry.py

直交基底での元の曲率・階数条件、自己対合非零の線形消去、有理曲線と零境界の各関数体上の三次・五次次元を再計算した。 方針と関連証明抜粋を組版。旧833件を順序通り保持。全834件一括・主原稿全体の組版・外部査読は未実施。


## 階数二混合支持の一成分対合の全排除（第394版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_single_entry.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_rank_one.py

元の階数方程式と全残差、二つの符号と四乗根を含む各関数体で三次・四次の次元障害を再計算した。 方針と関連証明抜粋を組版。旧832件を順序通り保持。全833件一括・主原稿全体の組版・外部査読は未実施。


## 半単純補面の階数一混合支持三表の全排除（第393版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_rank_one.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_jordan_final.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_fourth.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even.py

元の曲率列、五ピボット後の残差、終結式、三行それぞれの関数体で元の十六列からの関係空間と次元下界を再計算した。 方針と関連証明抜粋を組版。旧831件を順序通り保持。全832件一括・主原稿全体の組版・外部査読は未実施。


## 半単純補面の偶次数・交差対合零の全候補（第392版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even_isotropic.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even_weyl.py

二行の階数方程式への代入、三角退化の混合グラフ、元の六関係から各関数体で次数五までの次元を検証した。 方針と関連証明抜粋を組版。旧830件を順序通り保持。全831件一括・主原稿全体の組版・外部査読は未実施。


## 半単純補面の偶次数・二つの非零対合の全分類（第391版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even_weyl.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_jordan_final.py

元の係数からの曲率、全ての冪零方向での絡作用式の消去、例外値を割らない四次恒等式を検証した。 方針と関連証明抜粋を組版。旧829件を順序通り保持。全830件一括・主原稿全体の組版・外部査読は未実施。


## 混合階数五の Jordan 補面に残る四表の完全分類（第390版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_jordan_final.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_fourth.py

元の曲率列・奇縮約小行列式・全残差消去、二つの平方根での四行列方程式と Weyl 自己同型の中心二次形式への作用を再計算した。 方針と関連証明抜粋を組版。旧828件を順序通り保持。全829件一括・主原稿全体の組版・外部査読は未実施。


## 第六形式が重複固有面だけに載る四表の全分類（第389版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_u_only.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_fourth.py

内部 Schur 条件、境界の核階数が全点で一定であること、三つの標数零関数体での四次元37を再計算した。 方針と関連証明抜粋を組版。旧827件を順序通り保持。全828件一括・主原稿全体の組版・外部査読は未実施。


## 四乗根の境界排除と Jordan 補面の平方障害（第388版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_fourth.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even.py

三既約成分の混合方程式・六関係・標数零関数体での五次元を検算し、Jordan 補面の固有面内曲率列を元の対称成分から再計算した。 方針と関連証明抜粋を組版。旧826件を順序通り保持。全827件一括・主原稿全体の組版・外部査読は未実施。


## 半単純補面で固有面次数が零と二の範囲の分類（第387版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_even.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_pure.py

曲率の追加項、四つの非可換行列恒等式、両側域の固有値、一側境界の奇縮約小行列式、r=−1 の行列式を検証した。 方針と関連証明抜粋を組版。旧825件を順序通り保持。全826件一括・主原稿全体の組版・外部査読は未実施。


## 重複固有面の二型の標準形と補面内五表の全分類（第386版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_complement_pure.py
    .venv/bin/python code/verify_scalar_minus_one_odd_three_eigenvalues.py
    .venv/bin/python code/verify_scalar_minus_one_odd_complementary_jordan.py

二型のネイティブな巡回テンソルから拡大ブロック、全曲率条件と六関係を検証し、混合行列と PBW 判定の依存検証二件を再実行した。 方針と関連証明抜粋を組版。旧824件を順序通り保持。全825件一括・主原稿全体の組版・外部査読は未実施。


## 二次二表の ut≠0 の全平坦化と四・五・六次の排除（第385版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_open.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_axis.py

全分岐で残余行列と多項式剰余を照合し、有理関数体と虚二次拡大上で次数別次元を再計算した。共通係数体の既存 Gaussian 経路は依存検証で再実行した。 方針と関連証明抜粋を組版。旧823件を順序通り保持。全824件一括・主原稿全体の組版・外部査読は未実施。


## 二次二表の非零自己対合かつ t=0 の全平坦化（第384版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_axis.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary.py

二表の残余階数条件、Gram 行列式、群作用、三つの標数零関数体での次数別次元を再計算した。 方針と関連証明抜粋を組版。旧822件を順序通り保持。全823件一括・主原稿全体の組版・外部査読は未実施。


## 二次二表の零自己対合における係数と第六次の排除（第383版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_quadratic_boundary.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_empty.py

零積障害、全係数代入、二次方程式による剰余、対角群作用、および有理数体・一変数関数体での第六次元を検証した。 方針と関連証明抜粋を組版。旧821件を順序通り保持。全822件一括・主原稿全体の組版・外部査読は未実施。


## トップが鎖の最上位文字に線形な三表の全分類（第382版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_linear.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_empty.py

三次縮約、全係数の線形消去、二つの代表の六関係と群を再計算した。 方針と関連証明抜粋を組版。旧820件を順序通り保持。全821件一括・主原稿全体の組版・外部査読は未実施。


## 二固有値混合型の四表の全排除（第381版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_empty.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_xp.py

奇縮約の小行列式、全平坦化の係数消去、および四成分の標数零の関数体での次数別次元を再計算した。 方針と関連証明抜粋を組版。旧819件を順序通り保持。全820件一括・主原稿全体の組版・外部査読は未実施。


## 二固有値混合型の十三表と交差四表の全分類（第380版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_mixed_xp.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_five_nil_three.py

元の曲率と奇列から四表の全係数を検算し、例外の両符号と二ピボット、および同型・群の基底変換を確認した。 方針と関連証明抜粋を組版。旧818件を順序通り保持。全819件一括・主原稿全体の組版・外部査読は未実施。


## 零交換子・階数五の冪零三ブロックの全分類（第379版）

    .venv/bin/python code/verify_scalar_minus_zero_rank_five_nil_three.py
    .venv/bin/python code/verify_scalar_minus_one_odd_remaining_rank_five.py
    .venv/bin/python code/verify_scalar_minus_one_odd_nil_flag_complete.py

五表の奇列と曲率、四表の矛盾、残る表の全係数、元の六列、重み付き Ore 拡大の恒等式を検算した。三次元因子の双対は Q(i) 上で四次まで全語を消去し左右の完全対を確認した。 方針と関連証明抜粋を組版。旧817件を順序通り保持。全818件一括・主原稿全体の組版・外部査読は未実施。


## 冪零旗の全正則表示と一交換子混合階数三の被覆（第378版）

    .venv/bin/python code/verify_scalar_minus_one_odd_nil_flag_complete.py
    .venv/bin/python code/verify_scalar_minus_one_odd_nil_flag_pairing.py
    .venv/bin/python code/verify_cy_ranktwo_regularity.py

元の16行16列テンソル、巡回性、六関係と分母、Ore 導分、三元双対の終結式と Tor に用いる級数を検算した。λ=0、μ=0、双方非零の三点の元の六関係でも七次まで独立に次元を確認した。 方針と関連証明抜粋を組版。旧816件を順序通り保持。全817件一括・主原稿全体の組版・外部査読は未実施。


## 冪零旗の横断性と可逆性（第377版）

    .venv/bin/python code/verify_scalar_minus_one_odd_nil_flag_pairing.py
    .venv/bin/python code/verify_scalar_minus_one_odd_nil_flag_vertical.py

両軌道の縦三列を構成し、特異な二表のピボットと両立不能な残余を恒等式で検算した。 方針と関連証明抜粋を組版。旧815件を順序通り保持。全816件一括・主原稿全体の組版・外部査読は未実施。


## 冪零旗の縦平方と射影階数（第376版）

    .venv/bin/python code/verify_scalar_minus_one_odd_nil_flag_vertical.py
    .venv/bin/python code/verify_scalar_minus_one_odd_rank_four_nil.py

奇 volume の列、一般の縦ブロックと水平外積式、射影階数一の証明に用いた小行列式、旗の基底変換、符号対合のトレース分母を恒等式で検算した。冪零二ブロックの検証も再実行した。 方針と関連証明抜粋を組版。旧814件を順序通り保持。全815件一括・主原稿全体の組版・外部査読は未実施。


## 対角表の完成と半単純星型の被覆（第375版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_diagonal_nonzero.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_antidiagonal_nonzero.py

元の六列・二つの基底変換、除外因子の関数体の五次元数、許容域の全係数 colon を検算した。共通の四平面検算を使う反対角表も再実行した。 方針と関連証明抜粋を組版。旧813件を順序通り保持。全814件一括・主原稿全体の組版・外部査読は未実施。


## 横断可逆束の反対角表の完成（第374版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_antidiagonal_nonzero.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_antidiagonal_slice.py

全列と六関係、除外因子の関数体の五次元数、許容域の四線・四平面・一超平面の全係数 colon を検算した。既分類の D=0 の検算も再実行した。 方針と関連証明抜粋を組版。旧812件を順序通り保持。全813件一括・主原稿全体の組版・外部査読は未実施。


## 可逆反対角束の第二垂直係数零（第373版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_antidiagonal_slice.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_invertible_binary_slice.py

六関係と元の全列の一致、除外曲線の関数体の五次元数、二つの平方根チャートで全係数の積階数と colon を検算した。共有した四平面の計算を使う既存1件を再実行し、方針と関連証明抜粋を組版。旧811件を順序通り保持。全812件一括・主原稿全体の組版・外部査読は未実施。


## 可逆対角束の第二垂直係数零（第372版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_invertible_binary_slice.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_invertible_fixed.py

元の全列との一致、除外境界の二つの関数体の五次元数、四つの平方根チャートで全係数の積階数と colon を検算した。変更した階数計算を使う既存1件も再実行し、方針と関連証明抜粋を組版。旧810件を順序通り保持。全811件一括・主原稿全体の組版・外部査読は未実施。


## 可逆対角束の符号固定部分（第371版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_invertible_fixed.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_invertible_line.py

六関係と全トップの一致、曲線 A=C−1 の関数体での四次障害、二つの平方根チャートの単元ピボットによる全係数の積階数と colon を検算した。例外直線の検算も再実行し、方針と関連証明抜粋を組版。旧809件を順序通り保持。全810件一括・主原稿全体の組版・外部査読は未実施。


## 可逆束の同型と対角例外直線（第370版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_invertible_orbits.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_invertible_line.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_rank_two_transverse.py

全トップの基底変換と正規化方程式、例外直線の六関係と四次障害、双対の四平面・二超平面の全係数 colon 等式を検算した。既存の平坦化条件を再実行し、方針と関連証明抜粋を組版。旧807件を順序通り保持。全809件一括・主原稿全体の組版・外部査読は未実施。


## 横断二方向結合と特異な束係数（第369版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_rank_two_transverse.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_rank_two_transverse_regular.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_transverse_regular.py

新規2件で (TR)、特異束の四表示と除外、(TN) の全重なり・Tor 上限・実在点の八階数、(TI) の全係数 PBW を検算した。共通の階数計算を使う既存1件を再実行し、方針と関連証明抜粋を組版。旧805件を順序通り保持。全807件一括・主原稿全体の組版・外部査読は未実施。


## 階数二結合の平面内曲率（第368版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_rank_two_in_plane.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_rank_two_in_plane_growth.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_horizontal_complete.py

新規2件は元の列・Schur 消去、四つの全列表示、五次元数の関数体計算を再生する。既存の水平曲率計算を再実行し、方針と関連証明抜粋を組版。旧803件を順序通り保持。全805件一括・主原稿全体の組版・外部査読は未実施。


## 一方向結合の最終分岐（第367版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_invertible.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_invertible_regular.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_transverse_basis.py

新規2件で元の五表示、五つの除外、最終族の全特殊係数での中心性と全重なり、実在点の八階数を検算した。共通の簡約処理を使う既存1件を再実行し、方針と関連証明抜粋を組版。旧801件を順序通り保持。全803件一括・主原稿全体の組版・外部査読は未実施。


## 非平方結合の第一自己対零と残余の階数条件（第366版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_null_first.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_zero_vertical_regular.py

新規1件は元の全列、L=1 の排除、全重なり、実在点の八階数と (BR) の多項式恒等式・t₀=0 の二型の元の列を検算する。既存1件を再実行し、方針と関連証明抜粋を組版。旧800件を順序通り保持。全801件一括・主原稿全体の組版・外部査読は未実施。


## 非平方結合の垂直交代ブロック零（第365版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_zero_vertical.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_zero_vertical_regular.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_null_pairing.py

新規2件で四つの標準表示の全列、三成分の除外、全係数の中心性・全重なり、実在点の八階数を検算。既存1件を再実行し、方針と関連証明抜粋を組版。旧798件を順序通り保持。全800件一括・主原稿全体の組版・外部査読は未実施。


## 非平方結合の第二束方向の自己対零（第364版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_null_pairing.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_binary_null_regular.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_transverse_regular.py

新規2件は元の曲率・列表示・三つの除外、全係数の中心元と全重なり、実在点の八階数を検算。共通の階数計算を使う既存1件を再実行し、方針と関連証明抜粋を組版。旧796件を順序通り保持。全798件一括・主原稿全体の組版・外部査読は未実施。


## 平方結合の横断族の全閉点（第363版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_transverse_basis.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_transverse_regular.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_smooth.py

新規2件は全係数の中心性と全重なり、実在点での巡回トップ・解消の八階数を検算。依存1件を再実行し、方針と関連証明抜粋を組版。旧794件を順序通り保持。全796件一括・主原稿全体の組版・外部査読は未実施。


## 平方結合と非退化第二形式（第362版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_smooth.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_singular_core.py

新規1件で元の曲率・両位置の正規化列、両接触成分と横断曲線 p²K=1 の関数体次元を検算。依存1件を再実行し、方針と関連証明抜粋を組版。旧793件を順序通り保持。全794件一括・主原稿全体の組版・外部査読は未実施。


## 平方結合と特異第二形式（第361版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_singular_core.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_square_singular_regular.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_horizontal_complete.py

新規2件は平坦化・十二移動・Tor の次数上限・巡回解消の全非零係数の階数を検算する。依存2件を再実行し、方針と関連証明抜粋を組版。旧791件を順序通り保持。全793件一括・主原稿全体の組版・外部査読は未実施。


## 非水平束の交代ブロック間の曲率零（第360版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_zero_cross.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_horizontal_complete.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_uncoupled.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_zero_block.py

新規1件は二つの標識を保った元の曲率、結合平方の場合の余因子、Schur 係数と特異境界の小行列式を検算する。既存依存3件を実行し、方針と関連証明抜粋を組版。旧790件を順序通り保持。全791件一括・主原稿全体の組版・外部査読は未実施。


## 非水平束の結合零の全分類（第359版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_uncoupled_boundaries.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_uncoupled_core.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_uncoupled_regular.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_uncoupled.py
    .venv/bin/python code/verify_scalar_minus_ternary_secant_square_regular.py

新規3件で境界七成分の有理関数体階数、元の曲率・六関係と変換、十五のモニックな簡約の全重なり、中心四次式と九次までの商次元、実在点 (1,0,1) での巡回トップおよび内部次数十二までの微分階数を検算した。最後は法101の下界と複体条件で標数零の完全性を得る。判定器は --parameters n o g で有理数を受け、必要なら有理数階数に戻る。既存依存2件を再実行し、方針と証明抜粋を組版。旧787件を順序通り保持。全790件一括・主原稿全体の組版・外部査読は未実施。


## 非水平束の水平鉛筆と結合零（第358版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_singular_pencil.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_uncoupled.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_zero_block.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_square_pencil.py

新規2件で二元支持と共通因子の曲率、特異主ブロックの核との対、三元鉛筆の行列式、結合零の余因子恒等式を元の曲率から記号検算した。既存依存2件を再実行し、方針と関連証明抜粋を組版。条件の必要性、特異鉛筆の被覆、平方零・回文三次による排除は本文で証明。旧785件を順序通り保持し、全787件一括・主原稿全体の組版・外部査読は未実施。


## 一交換子の非水平束・混合対称ブロック零（第357版）

    .venv/bin/python code/verify_scalar_minus_one_odd_star_graph_zero_block.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_horizontal_complete.py
    .venv/bin/python code/verify_scalar_minus_one_odd_star_square_pencil.py

新規1件で元の平坦化の曲率、六関係と他の五列、同型と単冪せん断の多項式を検算した。既存の水平束・平方を含む束も再実行した。全次数の存在は自己同型 Ore 拡大、全群と単冪中央化群は本文の証明による。方針と対象証明の抜粋を組版し、旧784件を順序通りに保持。登録785件の一括再実行、主原稿全体の組版、外部査読は未実施。


## 交差積型・接線型の全排除（第356版）

    .venv/bin/python code/verify_scalar_minus_ternary_crossed_pencil.py
    .venv/bin/python code/verify_scalar_minus_ternary_tangent_pencil.py
    .venv/bin/python code/verify_scalar_minus_ternary_common_factor.py
    .venv/bin/python code/verify_scalar_minus_ternary_secant_square_regular.py

新規2件は次数四の重なり行列から必要小行列式を再計算し、残る三次導分条件を全係数で検算する。交差積型の退化点では次数四の81語に三関係を全位置で課して商次元15を別に確認した。平方零元と増大障害による排除は本文で証明した。既存依存2件も実行し、方針と三元核の証明抜粋を組版。旧782件を順序通りに保持した。登録784件の一括再実行、主原稿全体の組版、外部査読は未実施。


## 共通因子鉛筆と二平方射影（第355版）

    .venv/bin/python code/verify_scalar_minus_ternary_common_factor.py
    .venv/bin/python code/verify_scalar_minus_ternary_secant_square_core.py
    .venv/bin/python code/verify_scalar_minus_ternary_secant_square_regular.py
    .venv/bin/python code/verify_scalar_minus_ternary_product_line.py
    .venv/bin/python code/verify_scalar_minus_ternary_one_square_projection.py

新規3件は共通因子の二つの重なり、二平方の導分、全係数のモニック基底と Hilbert 級数、三中心四次元と自由性に使う次数十までの階数、実在点 (2,0,0,0,0) の巡回トップ・混合像と次数十四までの全ランクを確かめる。実在点の解消は mod 101 の階数下界が複体条件の上界に達する。判定器は --parameters a B C d f で有理数入力を受け、下界が足りない次数は有理数階数に戻る。(1,0,0,0,0) の排除も確認した。全閉点の次数上界・同型・単冪中央化群は本文の証明による。既存依存2件も実行。方針と証明抜粋を組版。旧779件は順序通り保持し、全782件一括・主原稿全体の組版・形式検証・外部査読は未実施。


## 積・平方の射影直線の全排除（第354版）

    .venv/bin/python code/verify_scalar_minus_ternary_product_line.py
    .venv/bin/python code/verify_scalar_minus_ternary_alternating_line.py
    .venv/bin/python code/verify_scalar_minus_ternary_one_square_projection.py

新規1件は方向の両座標での三次小行列式、交換子の係数、Ore 商の定義イデアルの保存、平方直線の行列式 −4a³ を検算する。イデアルの増大障害と全係数の被覆は本文の証明による。既存依存2件も実行。研究方針・証明抜粋を組版。旧778件は順序通り保持し、全779件一括・主原稿全体の組版・形式検証・外部査読は未実施。


## 交代射影直線の全排除（第353版）

    .venv/bin/python code/verify_scalar_minus_ternary_alternating_line.py
    .venv/bin/python code/verify_scalar_minus_ternary_one_square_projection.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_three_quaternion.py

新規1件は四つの三次関係の係数、Schur 補、全正規語の従属式、平方零となる係数式を有理式で検算する。増大次数と積の入射条件は本文の全係数証明による。既存の射影・四元数の検算も実行。方針と証明抜粋を組版。旧777検証を順序通り保持し、全778件一括・主原稿全体の組版・形式検証・独立査読は未実施。


## 一平方方向の二文字射影（第352版）

    .venv/bin/python code/verify_scalar_minus_ternary_one_square_projection.py
    .venv/bin/python code/verify_scalar_minus_ternary_linear_window.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_three_quaternion.py

新規検算は二文字鉛筆の代表で三次交差の次元を再現し、Jordan 型の全記号三次簡約・階数下降・最終二行の零を確かめる。一般の鉛筆の被覆と排除は本文の証明による。後二件は既存依存検算。研究方針と証明抜粋を組版した。旧776件は順序通り保持し、全777件の一括再実行・主原稿全体の組版・形式検証・独立査読は未実施。


## 二平方方向の横断線形全排除（第351版）

    .venv/bin/python code/verify_scalar_minus_ternary_linear_window.py
    .venv/bin/python code/verify_scalar_minus_ternary_two_square_transverse.py
    .venv/bin/python code/verify_scalar_minus_ternary_three_squares.py

新規検算は均衡する軸での三次の列階数、二横断文字の係数核、一横断文字の多項式係数式と語の同値類を確認した。長い語の独立性と一般係数の排除は本文で証明している。続く二件は既存の依存検算。研究方針と新節を含む証明抜粋を組版した。旧775件を保持した。全776件の一括再実行・主原稿全体の組版・形式検証・独立査読は未実施。


## 二平方方向の横断平方係数が非零の全点（第350版）

    .venv/bin/python code/verify_scalar_minus_ternary_two_square_transverse.py
    .venv/bin/python code/verify_scalar_minus_ternary_three_squares.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_three_quaternion.py

新規1件は三次九列の核、六関係と双対十関係の直交、二次式の終結式、退化点・重根、成長不等式の有理式、横断線形の九入力で三次元数11・12を検算した。境界の必要条件と左イデアルの消滅は本文で証明した。既存2件は依存する三平方・四元数の検算である。全閉点の証明は本文の正規列と中心上の台の議論にある。方針と新証明抜粋を組版した。旧774件は順序通り保持し、全775件の一括再実行・主原稿全体の組版・形式検証・独立査読は未実施。


## 水平平方のない全係数と三平方方向（第349版）

    .venv/bin/python code/verify_scalar_minus_ternary_nonsquare.py
    .venv/bin/python code/verify_scalar_minus_ternary_three_squares.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_three_quaternion.py

前二件は P9–P14 の次数三・四の有理数階数と P12 の三小行列式、三平方の三次係数核、色ねじり後の双対四式を検算した。第三は四元数表の既存検算。全係数での正則性・同型・全群は本文の証明による。既存772件を順序通りに保持した。研究方針と新証明を含む抜粋を組版した。全774件の再実行、主原稿全体の組版、形式検証、独立査読は未実施。


## 可逆割線全域と負恒等の三元商（第348版）

    .venv/bin/python code/verify_semisimple_direct345_secant_surface.py
    .venv/bin/python code/verify_semisimple_direct345_secant_branch_curves.py
    .venv/bin/python code/verify_semisimple_direct345_secant_flag_curve.py
    .venv/bin/python code/verify_semisimple_direct345_secant_dual.py
    .venv/bin/python code/verify_scalar_minus_zero_rank_three_quaternion.py

新規1件は二入射枝の整数係数擬剰余、稠密な検算座標の非消滅、全係数での六関係の交換像を確認した。続く4件は選んだ既存依存検算。負恒等の三次欠損等式は (SR3-1) の分解と次数三の完全列から本文で証明した。旧771件は順序を保って全て登録。研究方針と関係する証明の抜粋を組版した。全772件の再実行、主原稿全体の組版、形式検証と独立査読は未実施。


## 可逆割線の第347版

    .venv/bin/python code/verify_semisimple_direct345_secant_branch_curves.py
    .venv/bin/python code/verify_semisimple_direct345_secant_flag_curve.py
    .venv/bin/python code/verify_semisimple_direct345_secant_one_collision.py

最初の検算は二変数で両枝の判別式・終結式と右核の枝交換を確認し、二つの非垂直曲線では八つおよび四つの方向で三写像の閉性と全ての分母の例外を求める。
二番目は八周期を一変数の二次拡大上で検算し、二つの既約な例外因子の数体でも同じ表を計算する。
三番目は共通化した八周期の検算を第346版の固定係数で再実行したもの。旧769件を順序通りに保持し新規2件を登録。
研究方針と該当証明の抜粋を組版した。全771件の一括実行、主原稿全体の組版、形式検証と独立査読は未実施。


## 可逆割線の第346版

    .venv/bin/python code/verify_semisimple_direct345_secant_one.py
    .venv/bin/python code/verify_semisimple_direct345_secant_one_collision.py

係数体上の演算とノルム・判別式による特殊化、残った全共役での階数と colon の閉性を検算した。
2a²=1 の八周期は次数八の数体、2a²=−1 の合流は各枝の被約四点で計算した。前版の767件に上記2件を追加した。
全769件の一括再実行、主原稿全体の組版、形式検証、独立査読は未実施。研究方針と関係する証明節の抜粋を組版した。
二変数の一般割線に同じ計算を直接適用した別試行は180秒で打ち切り、その試行からは結論を採用しなかった。


## 可逆割線の第345版

    .venv/bin/python code/verify_semisimple_direct345_secant_dual.py
    .venv/bin/python code/verify_semisimple_direct345_secant_unit.py
    .venv/bin/python code/verify_semisimple_direct345_secant_half.py

双対は全係数で四つの圧縮小行列式、a=±1 は有理関数体上の五次商の次元58、κ=−1/2 は共役する二平面の包含・次元・右核を厳密検算した。既存の割線軸も再実行した。研究方針と既存の依存節を含む証明抜粋（6頁）を LuaLaTeX で組版した。主原稿全体の組版は未実施。既存764件を順序通りに保持し3件を追加。全767件の一括再実行、形式検証、独立査読は未実施。


## 可逆接線と可逆割線軸（第344版）

再現は次の二コマンド。既存762件を保持し、現行課題の末尾に追加した。大容量入力は不要。

    .venv/bin/python code/verify_semisimple_direct345_tangent_open.py
    .venv/bin/python code/verify_semisimple_direct345_secant_axis.py

両方を実行し、四次形式、双対の次元と非退化対合、一次生成右イデアルの包含・全次数の colon 等号を検算した。係数は有理数上の一変数多項式で、階数下界の証拠となる小行列式の許容既約因子は各剰余体で検査する。接線は23行、割線軸は11行。割線の座標二平面の四行式も記号的に照合した。さらに既存 DIRECT345 と DIRECT349 を再実行し、候補の正規化と b=±1 の五次元数58の検算が通った。固定 κ の一般点への拡張はバー複体の論証による。研究方針と、既存二節を含めた新証明の抜粋（5頁）を LuaLaTeX で組版した。主原稿全体の再組版、全764件の再実行、形式検証・外部査読は未実施。


## 正本と選択

- 主張・仮定・証明の所在・確実性は `CLAIMS.json`、証明本文は `../papers/as4.tex` と `proofs/`。
- 登録済み検証は `STATE.json` の課題別 `validation_commands`。主課題 `SEMISIMPLE-ATLAS-003` の927件を順序・引数ごと保持する。他の課題には重複するコマンドと補助検査もある。必要な名前だけ `../scripts/research_context.py` で抽出する。
- 計算入力と証明書は `../research_inputs/` と `../certificates/`。大きな圧縮ファイルにも元係数の厳密検証を支える入力が含まれるので、サイズだけでは除去しない。
- 固定検証器の既定実行がSHA・既存記録の照合だけの場合と、`--run` 等による元行の再生成・再乗算を区別する。引数は各検証器で確認する。
- 文献由来の定理、本文の論理、有限恒等式の計算、形式証明、第三者監査は別々の状態である。形式検証・第三者査読・新規性の独立確認は今回行っていない。

## 再実行に資源上の制約がある検証

台帳に証明記載・内部点検・計算の成功が記録されていることと、現在の環境での再実行は区別する。本書の個別結果は指定した範囲での確認であり、主課題927件の一括成功を意味しない。

旧327件を分割再実行した記録では322件がPASS、次の5件には資源不足・時間切れが残る。これは代数的な不一致を示す記録ではなく、同時にPASSでもない。正確な引数と既存ログの場所はSTATEの `last_checkpoint.verification.known_replay_limitations` を参照する。

| 検証器 | 既存記録上の制約 |
| --- | --- |
| `verify_first_I_quadratic_scalar_poles.py --pole C2 --curve 38` | GMPのメモリ割当失敗。旧長時間profileでも2 GiB制約に達した |
| `verify_first_I_H6_marker_rows.py` | 300秒で時間切れ |
| `verify_first_I_E_weight_cross_exclusion.py` | FLINTのメモリ割当失敗 |
| `verify_first_I_diagonal_generic_parent_rank_open_ghost.py` | 300秒で時間切れ |
| `verify_first_I_diagonal_general_quadratic_parent_J_quotient_polynomial_seven_source.py` | 300秒で時間切れ |

既存の採用時の個別検証とこの再実行制約を分ける。同じ停止済み巨大計算を無変更で繰り返さず、必要な命題と係数域を固定して別手法を選ぶ。局所化・分母・一般点/全閉値、必要性/十分性の区別を保つ。

## 方針点検で確認した数学と小計算

[CLASSIFICATION_ROUTE](notes/CLASSIFICATION_ROUTE.md) の帰着・残余の指定本文を限定読解し、別担当による該当節の照合も行った。二参照への全帰着と全既存終端定理の独立再監査ではない。
四単根の導関数平方の四一致型は既存の親判別式・三つの部分分数恒等式から直接導き、ノートに証明を収録した。これで残余のAS十分性まで閉じたとはしていない。

| 確認 | 結果と限界 |
| --- | --- |
| 接線RP1の双対次数二 | 境界の右colon段階に必要な yz∈wE1 が成立しない。wE1のrank3、yz追加でrank4。定数係数の障害なのでchart全域。代数の非Koszul性の主張ではない |
| 一般QQ(B)の関係挿入 | 次数3のrank44・商次元20、次数4のrank221・商次元35。有限次数の必要条件 |
| B=2、QQ上 | 次数3・4・5の商次元20・35・56。次数5のrank968。単点の必要条件でありAS十分性ではない |
| 一般QQ(B)の次数5 | 次数4を含む45秒上限でexit124。未完・再試行なし。次数6は未実行 |

再現用の二つの小ソースを置く。追加の大容量入力は不要で、SymPyを使う。

    python3 code/verify_semisimple_direct345_tangent_filtration_obstruction.py
    python3 code/probe_semisimple_direct345_tangent_hilbert.py
    python3 code/probe_semisimple_direct345_tangent_hilbert.py --generic --degrees 3 4

停止した一般次数5を含める場合は既存の制約と目的を先に確認する。今回の記録はこれを通常キューへ追加する指示ではない。
この二ソースは方針検討の再現用であり、登録検証や現在の通常キューへ無条件に追加する指示ではない。

## 実行環境

通常の管理用Pythonは標準ライブラリで動く。数学検証のPython依存は `../requirements.txt`、追加のSingular/FLINT/C++環境と個別予算は [LOCAL_SINGULAR_SETUP.md](audits/LOCAL_SINGULAR_SETUP.md)、組版はルートREADMEと `.latexmkrc` を参照する。認証や外部依存が利用できなければ未実行として保存する。

`make context` は読み取りのみ。`make check` は課題構造と必要ファイルの検査であり、数学証明を確認しない。`make verify` と管理ドライバの課題検証は広い範囲を実行するので、全資産のある環境と十分な既定予算を必要とする。個別の依存だけを点検した作業を全件PASSとして報告しない。

## 配置と管理コードの確認範囲

現在の分類状態・主原稿・全証明の入力構造は、本書冒頭と `papers/series.json` に従う。課題の構造、登録された検証コマンド、主張台帳を、本文の編集だけを理由に変更しない。

管理コードには既存のcontext/fingerprint 6件、進捗gate 21件、runtime 21件、分類優先route 8件の成功記録があり、lock解放・変更検出等の小fixture確認もある。
今回の方針点検では管理コードを変更せず、それらの回帰テストを再実行していない。
読み取り用contextは現在のSTATEから課題ID・数学revisionと登録検証を表示する。現在の入口は `research/HANDOFF.md` とし、旧課題数・旧revisionを再開指示に使わない。

更新した研究方針はLuaLaTeXとrepoのlatexmkレシピで4頁に組版し、全頁の配置を目視確認した。PDF/SyncTeXはbuildに出力し、欠字・未解決参照・はみ出しをログで検出していない。
組版には不足するformat・LuaTeX-jaを補う一時的な既存TeX環境を用い、環境固有パスをrepoへ含めていない。
日本語font設定等のパッケージ警告は残る。主原稿全体の組版とVS Code UIの実操作は未実行。





