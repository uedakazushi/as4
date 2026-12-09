# AS4 の全既約成分・次元：現行ノート

2026-12-03 / モジュライ研究第31版・研究第508版。
入口は [研究方針](plan_ja.tex)。証明の正本は独立稿 [as4-moduli.tex](../papers/as4-moduli.tex)。
標数零の代数閉体上の標準14641型四次元二次AS正則代数について、通常の次数付き同型で飽和した関係六平面の被約閉包を扱う。 **全既約成分数は277**。次元24から15まで降順に **2、2、1、2、1、7、18、27、69、148** 成分である。 [全体定理](proofs/MODULI_COMPLETE.tex)・[成分別台帳](STATE.json)

## 対象と達成基準

標数零の代数閉体上、連結・局所有限・次数一生成、大域次元4、Hilbert級数 `(1-t)^(-4)` のAS正則代数を次数付き同型で分類する。まず `Gr(6,16)` 内の関係点集合 U とその被約閉包の全既約成分を決め、各成分について一般表示、関係空間次元 D、一般自己同型群次元 a、有理同型商次元 D−16+a を確定する。任意基底の平坦モジュライスタック、CY部分、indexed Z-algebra は別問題である。

完成には有限係数被覆からの網羅性、像閉包の包含・重複の除去、各成分の次元と一般点の確定が必要。七スペクトル型・38参照・係数チャート数・文献の族数を成分数へ読み替えない。指定終端群の全twist像を分解できたことと、全AS関係閉包の成分を認定できたことも区別する。

## 全体を覆う層と成分数

| 射影自己同型群 | 対象の被覆 | 決定した範囲と残余 |
|---|---|---|
| 有限 | 四十九スペクトル | 非スカラー159、恒等14、負恒等20成分が完結。原始四乗根は各符号7。[負恒等の総括](proofs/MODULI_STAR_GRAPH_BOUNDARIES.tex) |
| 正次元でトーラスを含む | 六重みの固定六平面 | 全係数を被覆。各重みの表から五つの共有成分をまとめると相異なる63成分。[六重みの和](proofs/MODULI_TORUS_TOTAL.tex) |
| 正次元で非スカラートーラスを持たない | 半単純基底上の全単冪群と特殊標識 | 被覆完了。七つの相異なる全体成分で尽きる。[全単冪型](proofs/MODULI_RESIDUAL_COUNT.tex) |

## 層別の定理

| 層（通常の次数付き同型） | 結論 | 証明 |
|---|---|---|
| 原始四乗根・正交換子 | 有限群の四行の全係数は六辺、C、Wの三成分に入る | [全四行](proofs/MODULI_PRIMITIVE_POSITIVE_COMMUTATORS.tex) |
| 原始四乗根・純交換子零 | 巡回縮約、二重点、非一様二点、B₁・B₂nの全二点、B₂sの差射影、平面四点の通常像を被覆。三・四基点とB₂s全域も被覆済み。U₁₁₁とU₂₁の主部は第一形式成分に入る | [二重点・B₁](proofs/MODULI_PRIMITIVE_LENGTH_TWO.tex)・[横断親](proofs/MODULI_QUARTER_TRANSVERSE_PARENTS.tex)・[非一様二点](proofs/MODULI_QUARTER_NONUNIFORM.tex) |
| 負恒等・混合階数5の全AS通常像 | 14相対成分（19次元1、17次元2、16次元7、15次元2、14次元2）。零交換子・一交換子の全係数を統合 | [零交換子](proofs/MODULI_MIXED_FIVE_COMPLETE.tex)・[一交換子と全体](proofs/MODULI_ONE_COMMUTATOR_RANK_FIVE.tex) |
| 符号対合・奇二関係・交代語あり・可逆隣接行列 | 接線の全通常像は17次元割線成分の因子 | [全係数の平滑化](proofs/MODULI_SIGNED_INVERTIBLE_PENCILS.tex) |
| 正則単冪中山 | 通常像の相対四成分・全係数の通常同型と全自己同型群を決定。全体成分の判定も完結。IはY1983の因子、IIは15次元全AS成分、IIIは量子、IVは単一平方と単一積の交叉に含まれる | [最高部の決定](proofs/MODULI_REGULAR_UNIPOTENT_TOP.tex)・[四係数源](proofs/MODULI_REGULAR_UNIPOTENT_CY.tex)・[包含先](proofs/MODULI_REGULAR_UNIPOTENT_ORE.tex) |
| 位数六・四単根・有限射影群 | 二スペクトルを六つの剛性軌道成分で完結。重根の通常Clifford基底は既認定成分に集約 | [位数三の標識](proofs/MODULI_SIX_SIMPLE_SPECTRA.tex) |
| 重み0001・量子三空間基底 | 全係数・全自己同型の三相対成分を決定。巡回展開の唯一の包含先は巡回Sklyanin–Ore成分 | [量子基底のOre拡大](proofs/MODULI_QUANTUM_BASE_ORE.tex) |
| 重み0001・次元17以上 | 18次元の量子成分と17次元の三成分で尽きる。二変数二次導分と剪断文字の全17次元像は量子成分に入る | [Ore拡大の分類](proofs/MODULI_TORUS_0001.tex) |
| (3,1)型の真の中山単冪部・非スカラートーラスあり | 二つの16次元相対成分。各一般点の唯一の包含先は量子18次元・単一平方17次元。非トーラスの残りは半単純部が±Iのみ | [固有線の合流](proofs/MODULI_JORDAN31_TORUS.tex) |
| 重み0011・両平面反対固有値・極大トーラス次元二 | Q, V, E, 交換割線の四つの15次元成分 | [四単根参照](proofs/MODULI_TORUS_0011_OPPOSITE.tex) |
| 重み0011・極大トーラス次元三以上 | 量子、二つの交換型、単一積の四成分。0112との同時標識を持つ点の全閉包もこれに一致 | [二標識の全通常像](proofs/MODULI_TORI_0011_0112.tex) |
| 位数六・重根・有限群の負恒等基底 | 混合階数四・五・六を全排除。残りは零と三 | [混合階数による排除](proofs/MODULI_SIX_HIGH_MIXED.tex) |
| CY二交換子・奇数位数標識 | 全特殊係数を含め有限射影群のtwistを排除。位数三のCY逆基底でなお扱うべき交換子数は零と一 | [成分群による排除](proofs/MODULI_CONNECTED_MARKINGS.tex) |
| 総数 | 63+7+159+14+20+2×7=277。各符号で U₂₁⊂cl(U₁₁₁)⊂Zᵢ,Ⅰ。 | [全体定理](proofs/MODULI_COMPLETE.tex) |
| 短い単冪型 (2,2), (2,1,1) | スカラーおよび全固有値重複度を処理。三固有値の三次共鳴から17次元の微分Ore成分、他の残表は既認定成分へ | [二固有平面](proofs/MODULI_SINGLE_JORDAN_TWO_PLANES.tex)・[三固有値](proofs/MODULI_JORDAN211_THREE_EIGENVALUES.tex)・[交代先頭](proofs/MODULI_JORDAN22_ALTERNATING_LIMIT.tex) |
| 有限射影群・非スカラー中山の全45スペクトル | 全係数の成分認定と被覆を完結。符号三重は12と9、符号二平面は4、原始四乗三重は各7、原始四乗二平面は19、重複度(2,1,1)の四乗根の残部はFB剛性16軌道 | [符号三重](proofs/MODULI_TRIPLE_SIGNED_FINITE.tex)・[二平面と全体の帰結](proofs/MODULI_QUARTER_FLAG_COMPONENTS.tex) |
| 負恒等・混合階数0 | 交換子数0,1,2,3の通常閉包は順に通常Clifford、一交換子反転偶、割線、Klein三交換子。四交換子は Z∞ の16次元因子。相対成分はこの五つで尽きる | [全被覆](proofs/MODULI_EVEN_TANGENT_DOUBLE_FACTOR.tex) |
| 負恒等・混合階数3 | 零交換子はYとZzb。二交換子は新しい17次元星型成分とZxp内の15次元像。三交換子は量子点。一交換子は冪零旗と半単純星型の二つの19次元成分、反射Oreの16次元部分像で尽きる | [零交換子](proofs/MODULI_MINUS_MIXED_THREE_ZERO.tex)・[二交換子](proofs/MODULI_TWO_COMMUTATOR_STAR.tex) |
| 真中山の単冪型(3,1)・正符号 | 全相対成分は17次元1・16次元5。前者はZ_xp+に一意包含、後者の第五行は0001。第二行は全体成分（横断切片の特殊ファイバー長9）。第一・第三行はY956、第四行はY953で全係数を被覆した | [不変反巡回形式の六枝](proofs/MODULI_JORDAN31_CY.tex) |
| 六つのトーラス重み | 全トーラスの和は相異なる63成分（18次元2、17次元7、16次元19、15次元35）。0001,0011,0012,0112,0123,0124 の各閉包は順に30,19,8,12,8,3成分（重み間で重複あり）。0001は三元26行の全自己同型を含む | [六重みの総括](proofs/MODULI_TORUS_TOTAL.tex)・[0001の総括](proofs/MODULI_TORUS_0001_COMPLETE.tex)・[T2–T11](proofs/MODULI_TORUS_0001_TWISTED_ROWS.tex)・[T16–T18](proofs/MODULI_TORUS_0001_LAST_THREE.tex) |
| 重み0001・三元巡回基底と例外T12–15 | P1の滑らかな三次は5成分、P2–P8の退化三次も全標識を被覆。T12–T15は15次元14成分 | [楕円反転](proofs/MODULI_TORUS_0001_ELLIPTIC.tex)・[退化](proofs/MODULI_TORUS_0001_CYCLIC_BOUNDARY.tex)・[例外四基底](proofs/MODULI_ORE_EXCEPTIONAL_FOUR.tex) |
| 有限射影群・真中山位数三 | 全10成分。18次元1、17次元3、16次元2、15次元4 | [CY逆基底の全標識](proofs/MODULI_THREE_NONISOTROPIC.tex) |
| 有限射影群・真中山位数六 | 全16成分。18次元1、17次元3、16次元4、15次元8。うち重根は10成分 | [負恒等逆基底の全標識](proofs/MODULI_SIX_POSITIVE_COMMUTATORS.tex) |
| 中心二元成分の認定点 | 十一個の巡回語による横断変分と一つの二次項から三次必要条件の完備局所環を決定。被約AS閉包は滑らかで成分は一意 | [共通の接方向と二重構造](proofs/MODULI_CENTRAL_BINARY_DOUBLE.tex) |
| 全14641 Frobenius係数空間 | Koszul点は開。構造定数の有限個の階数条件で判定できる。有限終端被覆を入力とする存在証明で、最大内部次数の数値は未決定 | [BILN Question 2.13と被約モジュライ](proofs/MODULI_APOLAR_OPENNESS.tex) |
| 四次テンソルの一定縮約階数層 | AS性は開。一つの全次数Koszul点から既約源全体の閉包包含を得る。各AS点で被約芽を同定 | [開性と四次直線](proofs/MODULI_APOLAR_OPENNESS.tex) |
| 位数六重根・反転偶で交換子数正 | 全係数で16次元四成分と17次元一成分。包含線階数三も17次元成分に入る | [全五成分](proofs/MODULI_SIX_EVEN_PENCILS.tex) |
| 位数六重根・混合階数三で零交換子 | 冪零二族の唯一の包含先と零水平ブロックの全有限群像を相異なる17次元成分として認定。中心線が非自明指標なら15次元二軌道。中心固定の一般半単純型も同じ二つの17次元成分で尽きる | [冪零の包含先](proofs/MODULI_SIX_RANK_THREE_COMPONENT.tex)・[零水平](proofs/MODULI_SIX_ZERO_BRACKET.tex) |
| 位数三の有限群・CY基底で交換子数0,1,2 | 零は例外Sklyanin二軌道、一・二は空。大交換子側も全係数で処理済み | [零交換子全係数](proofs/MODULI_THREE_ZERO_COMMUTATORS.tex)・[一交換子](proofs/MODULI_THREE_ONE_COMMUTATOR.tex) |
| 重み0011 | 全十九成分。高階四、両面対向四、一面対向一、積負一から一、積一から九。単冪を含む逆twistを全係数で被覆 | [十九成分と全群](proofs/MODULI_TORUS_0011_CY_NONPARABOLIC.tex) |
| 負符号・単冪型(3,1) | 正交換子の全係数と他の大半をトーラス成分で被覆。半単純3+1および零交換子・混合階数五の三表も含めて全係数被覆 | [全係数の選別](proofs/MODULI_JORDAN31_MINUS.tex) |
| 重み0112 | 全係数で18次元2、17次元5、16次元4、15次元1の十二成分。非半単純中山・特殊自己同型も被覆 | [端点積と二元形式の鉛筆](proofs/MODULI_TORUS_0112_COMPLETE.tex) |
| 位数三・有限群のCY中心拡大αと微分Ore大交換子層 | 全許容標識から18,16,16次元の三成分。微分Oreの二軌道の唯一の包含先はその18次元成分 | [位数三の中心と微分](proofs/MODULI_THREE_CENTRAL.tex) |
| CY中央終端・通常像 | 六関係独立な全係数の閉包は既認定Z_ce。標識を忘れた通常像に対する結論 | [退化三次を含む証明](proofs/MODULI_CENTRAL_TERMINAL_ORDINARY.tex) |
| 重み0012 | 全通常像は18次元1、17次元1、16次元3、15次元3 | [二段のOre拡大](proofs/MODULI_TORUS_0012.tex) |
| 通常Cliffordの反復twist | 元のClifford表示と射影標識を一意に復元。非恒等標識の像閉包の最高次元は20で、達成する相対成分は3個 | [復元定理](proofs/MODULI_CLIFFORD_TWIST_RECOGNITION.tex) |
| 位数12・有限群 | 8候補のうち6つが空。全ての基点・交換子数・特殊群を含む有限群部分の閉包は2つの16次元全AS成分 | [Hesse 標識](proofs/MODULI_ORDER_TWELVE_HESSE.tex) |
| 負恒等・混合階数4、交換子0・1・2 | 全係数被覆。閉包の分解は Z_ax ∪ Z22 ∪ Z∞ ∪ Z_cb ∪ W₂。W₂ は量子成分内の13次元部分 | [混合階数四](proofs/MODULI_MIXED_FOUR_CLOSURE.tex) |
| 負恒等・混合階数5、型 (2,1)+1 の二次二表 | 全AS係数が共通の18次元閉包を与える。含有成分は釣合い三固有値の19次元成分に限る | [二次二表](proofs/MODULI_MIXED_FIVE_TWO_SQUARES_CLOSURE.tex) |
| 負恒等・混合階数5、型 (2,1)+1 の xp 四表 | 全AS係数で一つの15次元既約閉包。唯一の含有成分は17次元。q 符号反転 twist の唯一の含有成分は18次元 | [四表](proofs/MODULI_MIXED_FIVE_XP_CLOSURE.tex) |
| CY・二交換子 | 全通常像の二成分は量子13次元・Veronese 14次元。特殊係数を含む一回の自己同型 twist の全像は16次元 | [CY の証明](proofs/MODULI_CY_SMALL_COMMUTATORS.tex) |
| CY・一交換子の (SRT1), (SRQ1) | 全通常像の三成分は18・17・17次元。17次元の二つは全 AS 成分。18次元像は19次元の Z_fd に余次元1で入り、含有成分は一意 | 同上 |
| 負恒等・混合階数5の釣合い三固有値族、CY一交換子・四交差分解可能 | 19次元の全 AS 成分をそれぞれ認定。四交差の片側・両零外側も同じ CY 成分に入る | 上記の二次二表・CY の証明 |
| CY・二重分裂の三・四交差と体積1/8の対角二交差 | 全通常像閉包は分解型19次元と非分解型17次元の二成分。非共有二平方の両交差チャートは分解型成分に入る | [CYの証明](proofs/MODULI_CY_SMALL_COMMUTATORS.tex) |
| CY・一交換子の非共有二平方射影 | 全通常像閉包は17・16・15次元の三成分。17次元部分は Z_fd に入り、他二つは18次元の Z_iso および Z_xp⁺ に入る | 同上 |
| 負恒等・混合階数5、Jordan 型十三表 | 被覆完了。全通常像の相対二成分は18次元・15次元。線形二表を後者に吸収し、残る五表を排除 | [Jordan 合流](proofs/MODULI_MIXED_FIVE_TWO_SQUARES_CLOSURE.tex) |
| 冪零二ブロックの反復自己同型 twist | 全係数で二回以内に尽きて六つの既認定成分の和に入る。例外の位数3・5の点により二成分を認定 | [特殊自己同型](proofs/MODULI_NIL22_ITERATED_TWISTS.tex) |
| CY・二重分裂の三・四交差と全対角二交差 | 通常像閉包の四成分は19・17・16・14次元。片外側の通常像は18・17次元。対角体積1/12の全 twist 像は15次元成分 | [外側と対角支持](proofs/MODULI_CY_EXTERNAL_AND_DIAGONAL.tex) |
| 真の中山が位数10・四単根、全支持 16383 | 全通常像は相異なる三つの16次元全 AS 成分。第一曲線は位数5の Clifford twist 成分と一致 | [三曲線](proofs/MODULI_NIL22_ITERATED_TWISTS.tex) |
| 負恒等・半単純補面の三支持 | 二支持も含めた全通常像は唯一の19次元釣合い成分内の18次元既約因子 | [三支持](proofs/MODULI_MIXED_FIVE_THREE_ENTRY.tex) |
| CY・二重分裂射影全体 | 全通常像の六成分は19,18,17,17,16,14次元 | [全支持](proofs/MODULI_CY_DOUBLE_SPLIT_REMAINDER.tex) |
| 原始四乗根二重固有平面・非交換割線 | 全正則係数は三つの16次元全 AS 成分を尽くす | [割線](proofs/MODULI_QUARTER_SECANTS.tex) |
| 中山位数5・10の四単根 | 全支持の通常閉包は35・44相対成分 | [全支持](proofs/MODULI_FIVE_TEN_SUPPORTS.tex) |
| 半単純補面四支持 | 全通常像閉包は19次元 Z₅,bal | [四支持](proofs/MODULI_MIXED_FIVE_NEGATIVE_CROSS.tex) |
| 原始四乗根二重平面、混合階数二 | 通常像は四成分。交換割線の全 twist は15次元の全AS成分 | [混合二関係](proofs/MODULI_QUARTER_TANGENT_POINTS.tex) |
| 位数7・14・20・28の全通常像 | 94相対成分のうち16軌道が全AS成分 | [全係数](proofs/MODULI_THREE_CYCLE_AND_TWENTY.tex) |
| トーラス重み0124 | 全係数が18・17・16次元の三成分をちょうど覆う | [Diamond判定](proofs/MODULI_TORUS_0124.tex) |
| トーラス重み0123 | 全係数は18次元1・17次元2・16次元4・15次元1の八成分 | [位数5・20への帰着](proofs/MODULI_TORUS_0123.tex) |
| 有限射影群の位数8 | 七スペクトルの全点を15次元14軌道成分と16次元4曲線で被覆 | [全七スペクトル](proofs/MODULI_THREE_CYCLE_AND_TWENTY.tex) |
| 文献の族名との対応 | 全関係閉包の成分性と網羅性は完結。既知族との個別の同型と文献照合には未処理項目がある | [文献比較](literature/CURRENT_COMPARISONS.md) |

## 全277成分の一般族と次元

一成分一行の一覧は `python3 code/verify_moduli_component_census.py --tsv` で取り出せる。一般族、一般全自己同型群、四つの次元、対応する成分証明のラベルを出力する。

表の「個数」は互いに異なる成分の数である。FBの16剛性成分には既知のType Hを一度だけ含める。21次元Y、19次元Z_zb、19次元Z_ax、17次元Z_cbを含め、個別次元認定数は277、全成分数は277である。有理20次元像W₀はYの余次元1部分、17次元像W_aはZ_axの余次元2部分なので、別成分として加算しない。全体の網羅性は全体定理で証明した。

| 成分の一般族 | 個数 | 関係空間 D | 一般 Aut次元 a | 軌道次元 | 有理同型商 | GL4商スタック |
|---|---:|---:|---:|---:|---:|---:|
| 通常graded Clifford | 1 | 24 | 1 | 15 | 9 | 8 |
| 負恒等・一交換子反転偶 | 1 | 24 | 1 | 15 | 9 | 8 |
| 非等方CY・三交換子 | 1 | 23 | 1 | 15 | 8 | 7 |
| 負恒等・二交換子割線 | 1 | 23 | 1 | 15 | 8 | 7 |
| 対称係数の中心拡大 | 1 | 22 | 1 | 15 | 7 | 6 |
| 可換三変数上の微分Ore拡大 | 1 | 21 | 4 | 12 | 9 | 5 |
| 負恒等・零交換子半単純 Y | 1 | 21 | 1 | 15 | 6 | 5 |
| 負恒等・滑らかなKlein三交換子 | 1 | 20 | 1 | 15 | 5 | 4 |
| 負三重の四次型 QH1（本文の Q₁） | 1 | 19 | 1 | 15 | 4 | 3 |
| 負恒等・一交換子冪零旗 | 1 | 19 | 1 | 15 | 4 | 3 |
| 負恒等・零水平ブロック Z_zb | 1 | 19 | 1 | 15 | 4 | 3 |
| 負恒等・二組の中心因子軸一致 Z_ax | 1 | 19 | 1 | 15 | 4 | 3 |
| 負恒等・混合階数5の釣合い族、CY一交換子四交差族 | 2 | 19 | 1 | 15 | 4 | 3 |
| 可換平面を持つ Ore 族 Z_xp⁺ | 1 | 18 | 2 | 14 | 4 | 2 |
| 量子多項式 | 1 | 18 | 4 | 12 | 6 | 2 |
| 正三重の三次固有線型 CH、h=±1（C±） | 2 | 18 | 1 | 15 | 3 | 2 |
| 負三重の四次型 QH2（Q₂） | 1 | 18 | 1 | 15 | 3 | 2 |
| 負恒等・一交換子半単純(2,2) Z22 | 1 | 18 | 1 | 15 | 3 | 2 |
| CY一交換子・共有平方 h=±i/4 | 2 | 17 | 1 | 15 | 2 | 1 |
| 負恒等の四表を含む Ore 族 Z_xp | 1 | 17 | 2 | 14 | 3 | 1 |
| CY一交換子・非分解四交差 | 1 | 17 | 1 | 15 | 2 | 1 |
| 等方外側 Z_iso、位数3 Clifford twist | 2 | 18 | 1 | 15 | 3 | 2 |
| 通常Sklyanin | 1 | 17 | 1 | 15 | 2 | 1 |
| S∞（Sklyaninの射影位数4通常twist） | 1 | 17 | 1 | 15 | 2 | 1 |
| 負恒等・中心二元核第二型 Z_cb | 1 | 17 | 1 | 15 | 2 | 1 |
| 三次元Sklyaninの巡回Ore拡大 | 1 | 17 | 2 | 14 | 3 | 1 |
| 三次元SklyaninのスカラーOre拡大 | 1 | 17 | 2 | 14 | 3 | 1 |
| 正三重の三次非固有線型 CN（N） | 1 | 17 | 1 | 15 | 2 | 1 |
| 支持956の対角 twist | 1 | 17 | 3 | 13 | 4 | 1 |
| 混合階数五・零自己対合の非対角通常族 | 1 | 17 | 1 | 15 | 2 | 1 |
| 同層の対向表 twist | 1 | 17 | 2 | 14 | 3 | 1 |
| 支持957,1017,1020,1983の対角 twist | 4 | 16 | 2 | 14 | 2 | 0 |
| 支持10175の対角 twist | 1 | 15 | 2 | 14 | 1 | −1 |
| 位数7・14・20・28の剛性軌道 | 16 | 15 | 1 | 15 | 0 | −1 |
| 位数8の四単根・三重型の剛性軌道 | 14 | 15 | 1 | 15 | 0 | −1 |
| 第六形式が補面にある対向表 | 1 | 17 | 1 | 15 | 2 | 1 |
| 位数20の支持991対角 twist | 1 | 16 | 2 | 14 | 2 | 0 |
| 原始八乗根二重固有平面の正則曲線 | 4 | 16 | 1 | 15 | 1 | 0 |
| 二重平面の単一互換 | 1 | 16 | 3 | 13 | 3 | 0 |
| 二補正の量子面 | 1 | 16 | 2 | 14 | 2 | 0 |
| 単一補正の符号三型 | 3 | 15 | 2 | 14 | 1 | -1 |
| 一交換子共鳴二面 twist | 1 | 16 | 2 | 14 | 2 | 0 |
| 位数十二 Hesse 標識 | 2 | 16 | 1 | 15 | 1 | 0 |
| 符号対合の可逆鉛筆 | 1 | 17 | 1 | 15 | 2 | 1 |
| 一交換子対向二面 twist | 1 | 16 | 2 | 14 | 2 | 0 |
| 位数四・支持487の対角 twist | 1 | 15 | 2 | 14 | 1 | -1 |
| 正則単冪中山の第二行 | 1 | 15 | 2 | 14 | 1 | -1 |
| 位数六・四単根FH軌道 | 6 | 15 | 1 | 15 | 0 | -1 |
| 重み0112・交差積の二族 | 2 | 16 | 2 | 14 | 2 | 0 |
| 位数三・中心拡大・中心固定 | 1 | 18 | 1 | 15 | 3 | 2 |
| 位数三・中心拡大・非自明中心指標 | 2 | 16 | 1 | 15 | 1 | 0 |
| 負行列式・両平面反対のE族 | 1 | 15 | 2 | 14 | 1 | -1 |
| 重み0011・一面対向 | 1 | 15 | 2 | 14 | 1 | -1 |
| 位数六反転偶・一交換子と三交換子 | 2 | 16 | 1 | 15 | 1 | 0 |
| 位数六反転偶・包含線 | 1 | 17 | 1 | 15 | 2 | 1 |
| 位数六反転偶・接線 | 2 | 16 | 1 | 15 | 1 | 0 |
| 位数六混合階数三・冪零二族の包含先と零水平ブロック | 2 | 17 | 1 | 15 | 2 | 1 |
| 位数六混合階数三・中心線の二つの非自明指標 | 2 | 15 | 1 | 15 | 0 | -1 |
| 位数三非等方・二重形式の三つの指標 | 3 | 17 | 1 | 15 | 2 | 1 |
| 位数三非等方・外積階数一の二軌道 | 2 | 15 | 1 | 15 | 0 | -1 |
| 二面トーラス・直交二鎖と二巡回 | 2 | 16 | 2 | 14 | 2 | 0 |
| 二面トーラス・二巡回固定線と四巡回 | 2 | 15 | 2 | 14 | 1 | -1 |
| 符号三重・孤立二軌道 | 2 | 15 | 1 | 15 | 0 | -1 |
| 符号二平面・奇二本の反対角割線と奇四本 | 2 | 18 | 1 | 15 | 3 | 2 |
| 符号二平面・第一対角割線 | 1 | 16 | 1 | 15 | 1 | 0 |
| 原始四乗三重・二つの反対角曲線 | 2 | 16 | 1 | 15 | 1 | 0 |
| 原始四乗三重・六軌道の両向き | 12 | 15 | 1 | 15 | 0 | -1 |
| 原始四乗二平面・両純項二旗の曲線 | 2 | 16 | 1 | 15 | 1 | 0 |
| 原始四乗二平面・両純対角と片純の孤立軌道 | 14 | 15 | 1 | 15 | 0 | -1 |
| 楕円反転のOre拡大 | 1 | 16 | 2 | 14 | 2 | 0 |
| 三元例外基底T12–15のOre拡大の追加枝 | 10 | 15 | 2 | 14 | 1 | -1 |
| 単冪(3,1)正符号第二行 | 1 | 16 | 2 | 14 | 2 | 0 |
| T18の二つの標識 | 2 | 16 | 2 | 14 | 2 | 0 |
| T16の特殊標識 | 2 | 15 | 2 | 14 | 1 | -1 |
| T2の因子軸交換 | 1 | 15 | 2 | 14 | 1 | -1 |
| 反射付き微分 Ore | 1 | 18 | 3 | 13 | 5 | 2 |
| 原始四乗根の単一剪断 | 2 | 16 | 2 | 14 | 2 | 0 |
| 四単純基点 H,P | 2 | 17 | 1 | 15 | 2 | 1 |
| 四単純基点 R と二重被覆 I | 2 | 16 | 1 | 15 | 1 | 0 |
| 三次指標付き微分Ore | 1 | 17 | 2 | 14 | 3 | 1 |
| 原始四乗根の巡回三次縮約 | 2 | 18 | 1 | 15 | 3 | 2 |
| 負恒等の二交換子星型 | 1 | 17 | 1 | 15 | 2 | 1 |
| 負恒等の一交換子星型 | 1 | 19 | 1 | 15 | 4 | 3 |
| 一重点Wの分裂 | 2 | 16 | 1 | 15 | 1 | 0 |
| 一重点Cと階数一釣り合い | 2 | 18 | 1 | 15 | 3 | 2 |
| 釣り合い非退化の第一形式 | 2 | 18 | 1 | 15 | 3 | 2 |
| 原始四乗根の六辺 | 2 | 16 | 1 | 15 | 1 | 0 |
| 平面四点 | 2 | 16 | 1 | 15 | 1 | 0 |
| 原始四乗根の二重根鉛筆零補正 | 2 | 15 | 1 | 15 | 0 | -1 |
| 一般化 Weyl 表のトーラス twist | 1 | 17 | 2 | 14 | 3 | 1 |
| 位数5、支持1021と共役 | 4 | 16 | 1 | 15 | 1 | 0 |
| 位数5・10、支持2044と共役 | 16 | 15 | 1 | 15 | 0 | −1 |
| 原始四乗根二重平面の交換割線 twist | 1 | 15 | 2 | 14 | 1 | −1 |
| 単一平方項 Ore 族 | 1 | 17 | 3 | 13 | 4 | 1 |
| 原始四乗根二重固有平面・非交換割線 | 3 | 16 | 1 | 15 | 1 | 0 |
| 位数10・全支持の第二・第三係数曲線 | 2 | 16 | 1 | 15 | 1 | 0 |
| 対角体積零 DD1、位数5 Clifford twist | 2 | 16 | 1 | 15 | 1 | 0 |
| 量子の互換twist T | 1 | 16 | 3 | 13 | 3 | 0 |
| 量子の二重互換twist D₁,₁、D₁,₋₁ | 2 | 16 | 2 | 14 | 2 | 0 |
| 負三重の四次型 QH4、h²=−1 | 2 | 16 | 1 | 15 | 1 | 0 |
| 負三重の四次型 QH5、p²=−1、ph²=−1 | 4 | 16 | 1 | 15 | 1 | 0 |
| 負恒等・零交換子 Jordan(3,1)、Jη(λ) | 4 | 16 | 1 | 15 | 1 | 0 |
| 半単純(2,2)境界のCY族 Z22,CY | 1 | 16 | 1 | 15 | 1 | 0 |
| 対角体積1/12の全自己同型 twist | 1 | 15 | 2 | 14 | 1 | −1 |
| double Ore Q、V | 2 | 15 | 2 | 14 | 1 | −1 |
| Sklyanin例外twist A± | 2 | 15 | 1 | 15 | 0 | −1 |
| FB1、ε=1（Type Hを含む） | 16 | 15 | 1 | 15 | 0 | −1 |
| PH1の八点 | 8 | 15 | 1 | 15 | 0 | −1 |
| Clifford–Ore Cκ,ρ(s)、κ²=−1、ρ⁴=1 | 8 | 15 | 2 | 14 | 1 | −1 |
| 半単純(2,2)の例外トーラス Z_tor,22 | 1 | 15 | 2 | 14 | 1 | −1 |

従って関係空間次元の分布は **24:2、23:2、22:1、21:2、20:1、19:7、18:18、17:27、16:69、15:148** である。商スタックの欄は成分内のAS点からなる不変稠密開 W の `[W/GL4]` の次元であり、U全体をスキームと仮定していない。PGL4商では各商スタック次元に1を加える。有理同型商の次元は変わらず、その商多様体の有理性や成分閉包の全境界点のAS正則性を主張しない。

相違の証明では、異なるDに加えて、一般Aut次元、真の中山自己同型のスペクトル・行列式、一次中心、関係平面の内在部分空間を使う。通常SklyaninとS∞は `dim(R∩Sym²V)` がそれぞれ0と2で分離する。正三重の C± は一般一次中心の次元1と0で分離する。同じ次元の像閉包が一致すれば、各稠密可構成像が交わることを使い、一般代数の非同型性を成分の相違へ移す。

Clifford成分はGL4不変な `Gr(6,Sym²V)` そのものであり、24係数に軌道次元を加算しない。通常Cliffordと量子の成分は相異なるが、全qᵢⱼ=−1のAS点で交わる。基点なしを保証する四二次式は qᵢ=zᵢ²−cᵢzᵢ₊₁zᵢ₊₂、c=(2,3,5,7)。非零座標があれば全座標が非零となり、四式の積の1=210という矛盾で示す。可換次数5の全射性も検算済みである。

## 主張の状態と依存

この表と `STATE.moduli` は新課題の入口であり、既存分類の `CLAIMS.json` と927登録検証を置換しない。本文に記載した証明、AIによる局所的な独立点検、厳密計算を区別する。人間の確認・形式証明・外部査読は未実施である。

| ID | 状態・内容 | 証明・依存 |
|---|---|---|
| MOD-001 | 既存有限被覆を入力とする証明あり。相対Autの既約成分の像閉包から包含極大なものを残す。 | `prop:moduli-extraction`。分類主稿の `thm:global-classification-atlas`, `cor:constructible-as-relation-locus` に依存。全入力の再監査は未実施。 |
| MOD-002 | 証明あり。次数3決定式の接空間と滑らかな源の微分を比較する局所成分判定。 | `lem:moduli-tangent`, `prop:moduli-certificate`。64×48のμ、60→80のΘ。AS正則性の有限判定ではない。 |
| MOD-003 | 量子の18次元成分。重み別手計算による証明と有理点検算。 | `lem:moduli-quantum-rank`, `thm:moduli-quantum`。成分自体は既知。 |
| MOD-004 | Q/Vの相異なる15次元成分。計算証明あり。 | `thm:moduli-qv`。Zhang–Zhangの全域AS、現行S稿の中山・非同型定理、有理数上の固定minor。 |
| MOD-005 | 通常Sklyaninの17次元成分。計算証明あり。 | `thm:moduli-sklyanin`。Smith–Stafford Theorem0.3、α=2,β=3,γ=−5/7。 |
| MOD-006 | 通常Cliffordの24次元成分。証明と計算証明あり。 | `thm:moduli-clifford`。可換二次形式系の基点なし、Cassidy–Vancliff定理と訂正の適用範囲、Θrank36。 |
| MOD-007 | 終端別の機械可読転記。部分抽出あり。 | `moduli/terminal_atlas.json`。38参照を全て索引、全表示抽出28・部分10・未抽出0。91チャート・215検算点、未抽出枝群7。全相対Autの分解証明書ではない。 |
| MOD-008 | 微分Ore族の21次元成分と発散零終端の剪断twist表示。証明・全記号恒等式・有理数計算あり。 | `thm:moduli-ore-component`, `prop:moduli-ore-terminal-image`。Liu–Wang–Wu Theorem3.3/Lemma1.3で全18係数のAS、Θrank39。 |
| MOD-009 | 対称中心拡大族の22次元成分。証明・全記号恒等式・有理数計算あり。 | `lem:moduli-central-all-AS`, `thm:moduli-central-component`。Iyudu–Shkarin Theorem1.1/Corollary6.1、Le Bruyn–Smith–Van den Bergh Theorem3.1.3、Θrank38。 |
| MOD-010 | 標準Sklyaninの全相対Aut分解、S∞の17次元成分。証明と計算証明あり。 | `prop:moduli-sklyanin-relative-aut`, `thm:moduli-infinity-component`。七支配成分＋64孤立射影枝。位数4枝のS∞への明示同型、Θrank43。 |
| MOD-011 | 例外二枝 A± の相異なる15次元剛性成分。数体上の計算証明あり。 | 例外節の成分定理。QQ(√−3)でμrank44、Θrank45、軌道15。全候補同型の排除と、四次トップから真の中山のスカラー因子も復元。 |
| MOD-012 | 全相対Autを含む像上界、発散零Ore≤24、CY中央終端≤23、Hesse型中心拡大≤22。証明あり。 | `prop:moduli-twist-image-upper-bound`, `cor:moduli-divfree-twist-upper-bound`, `prop:moduli-central-terminal-eight`, `prop:moduli-central-seven-two`。全モジュライの上界24は未証明。 |
| MOD-013 | Type H中心拡大の15次元剛性成分。数体上の計算証明あり。 | `thm:moduli-rigid-h-component`。LBSV Theorem3.2.6、QQ(i)でμrank44・Θrank45・軌道15。FB1の一点との明示同型により重複計数しない。 |
| MOD-014 | FB/PHの24剛性軌道とClifford–Oreの8成分。Hとの重複を除く追加は31成分。全FB/OS/RO twist像とPHの一部包含を証明。 | 有限終端節、`thm:moduli-clifford-ore-eight`, `prop:moduli-fb-all-twists`。`code/verify_moduli_finite.py` が全根、四次トップ、真の中山、同型・twist恒等式を厳密計算。PHの全twist部分像はMOD-021で分解済み。 |
| MOD-015 | 量子全twist像は正確に六成分。全AS側では新たに16次元三成分と巡回Ore17次元成分を認定し、Y₃/Y₄の包含を証明。 | `thm:moduli-all-quantum-twists`, `thm:moduli-cyclic-sklyanin-ore`, `prop:moduli-four-cycle-infinity-boundary`。全Autのブロック分解、全記号同定、`code/verify_moduli_quantum_twists.py`。 |
| MOD-016 | 正三重3成分、負三重8成分の相違と各次元。証明と全根の厳密計算あり。 | `prop:moduli-positive-triple-components`, `prop:moduli-negative-triple-components`, `cor:moduli-triple-eleven-distinct`。direct334・335・336・337の全域AS入力と `code/verify_moduli_hyperplanes.py`。 |
| MOD-017 | 正負三重固有値終端の全twist像の次元は正確に18、19。成分分解は未完。 | `prop:moduli-signed-triple-image-bound` の全係数正規化と上界、MOD-016の成分による下界。direct333〜338の分類入力、FH2の全記号Schur補条件の転記検証。 |
| MOD-018 | スカラーSklyanin–Oreの17次元成分と巡回Oreとの相違。証明と有理数上の厳密計算あり。 | `thm:moduli-scalar-sklyanin-ore`, `lem:moduli-sklyanin-ore-point-separation`。全域AS入力は巡回Oreと共通。一般第一点集合の平面三次曲線と孤立点、`code/verify_moduli_scalar_sklyanin_ore.py`。 |
| MOD-019 | 負恒等一交換子24次元成分と滑らかなKlein三交換子20次元成分。証明・固定minorあり。 | `thm:moduli-one-even-component`, `thm:moduli-three-even-component`。全係数AS入力はONE_EVEN_COMPLETE、THREE_SMOOTH_KLEIN_COMPLETE。有限体の非零minorを固定商・核で標数零へ持ち上げる。一般Autはともに1、商9/5、stack8/4。 |
| MOD-020 | 未認定超平面五分岐の全係数での既知成分への包含。 | `prop:moduli-five-boundaries`。CH正対称→CN正、CH負交代→各QH4、CH負対称→CN負/QH3→QH1。六経路36恒等式をLaurent多項式で照合。全Aut twist包含とは区別。 |
| MOD-021 | PH1の全twist部分像は正確16軌道、閉包の16成分は全て15次元。奇数側全8軌道のambient包含をMOD-025〜029で処理。 | `prop:moduli-ph-sixteen-orbits`, `prop:moduli-ph-one-even-boundary`。全Autの根、全非同型、奇数八O15minor。六軌道は既認定成分へ、残る二軌道はW₀を経て一意な21次元成分Yへ包含。 |
| MOD-022 | 原始八乗根(3,1)全twist次元18、非零追加項≤17、(2,2)全twist≤16。 | `prop:moduli-eighth-bounds`。全係数終端分類とIyudu–Shkarin出版版Theorems1.7/1.8の実26表、固定トップの有限minorパッチ、量子比の全射トーラス写像det−16。全像成分分解は未完。 |
| MOD-023 | 非等方CY三交換子の23次元成分と全通常表示の包含。関係成分は有理。 | `thm:moduli-cy-nonisotropic-component`, `prop:moduli-cy-nonisotropic-incidence`。全域ASな四点型8次元源、Θ37・飽和微分23。外積階数1/2/3全てで巡回核rank15を整数消去で証明。商8・stack7。商自体の有理性は未主張。 |
| MOD-024 | 負恒等二交換子割線の23次元成分。 | `thm:moduli-two-even-secant-component`。FACTOR_CURVEの全域AS条件、滑らか16次元源、Θ37・飽和微分23。CY成分とは真の中山I/−Iで分離。 |
| MOD-025 | 負恒等一交換子冪零旗の19次元成分。PH奇数4軌道の追加包含も証明。 | `thm:moduli-nil-flag-component`, `prop:moduli-ph-further-boundaries`。滑らか7次元源、Θ41・飽和微分19。PH(1,1,−1)→Klein20、PH(1,−1,−1)→割線23、PH(−1,1,±i)→冪零旗19。 |
| MOD-026 | 零交換子Jordan(3,1)の相異なる16次元4成分とQH3全twist像の8成分分解。 | `thm:moduli-qh3-four-components`, `prop:moduli-qh3-full-twists`。全λでAS、同型 iff η一致・λ′=±λ、全4根でΘ44・飽和微分16。部分像の15次元4軌道閉包をambient成分へ加算しない。 |
| MOD-027 | W₀は20次元既約像で、その唯一の含有成分は半単純Yである。 | thm:moduli-nil-zero-image。13次元源、apolar完全交叉と零化対Z,Uの直接Koszul証明、像次元20、PH接空間21。成分への包含はMOD-029、有理性はMOD-030。 |
| MOD-028 | 非等方CY三交換子全twist次元23、CY c≥3全twist次元23以上24以下。 | `prop:moduli-cy-nonisotropic-twist-dimension`, `cor:moduli-cy-large-commutator-bound`。全特殊値の有限実係数源≤8と全相対Aut上界。全体の最大次元24は全体定理による。 |
| MOD-029 | W₀を含む成分Yは一意かつ21次元。一般Aut1・有理同型商6・GL4商スタック5。 | lem:moduli-ternary-curvature、lem:moduli-semisimple-source、thm:moduli-semisimple-zero-component。滑らかな16次元源＋内在分解6−トップ倍率1、PHへの曲線、三元核の有限AS判定、PHでX3正則。全4次元atlasの網羅性に非依存。 |
| MOD-030 | W₀は有理20次元。Yの余次元1部分で、一般Aut1・有理同型商5・GL4商スタック4。 | prop:moduli-nil-zero-rational。中心線・零化線・超平面の内在復元、旗8＋正規化係数12の有理座標。商そのものの有理性は未主張。 |
| MOD-031 | 零水平ブロック族の有理19次元成分Z_zb。一般Aut1、有理同型商4、GL4商スタック3。 | `thm:moduli-zero-bracket-component`。LBSV正規拡大判定・IS三元分類、滑らか14係数源、QQでΘ41・飽和微分19。既知中央拡大の符号twistであり族の初出性は主張しない。 |
| MOD-032 | H,K可逆で四列独立は自動。Schur二重被覆全体は既約、h=0の全候補もY。 | `prop:moduli-curvature-independence`, `lem:moduli-schur-cover-irreducible`。根基恒等式とHesse直線上の非平方性。 |
| MOD-033 | C_F²=γ(F)I。全半単純・中心平方零・c=0層の閉包は18次元固有束像と16次元零切断像の二成分。 | `lem:moduli-curvature-square`, `prop:moduli-central-square-zero-two-images`。四重被覆の既約性と階数3固有束。前者⊂Y、後者⊂Z_scOre∩Z_zb。ambient成分数には加算しない。 |
| MOD-034 | D可逆・λ≠0の拡張Schur源でrankH=rankK=2または1の全像はY。 | `lem:moduli-rank-two-source`, `prop:moduli-rank-two-in-y`, `lem:moduli-rank-one-source`, `prop:moduli-rank-one-in-y`。既約源15/13次元、実際の代数曲線、QQでΘ39とX3正則性。 |
| MOD-035 | D可逆・λ≠0の逆Schur源の全像⊂Y∪Z_zb。 | `cor:moduli-invertible-schur-cover`。rankH=3,2,1はY、rankH=0はZ_zb。全半単純三対一c=0層への適用はMOD-038。D特異の全AS像包含はMOD-042・047・048、限定層全体の閉包はMOD-049。 |
| MOD-036 | D特異はFとgの共通欠落方向の存在と同値。一般階数はrankD=6−2m+rank(β\|Q2)。 | `prop:moduli-singular-schur-recognition`、`lem:moduli-singular-gram-rank`。apolar14641・c=0・標準半単純分解・λ≠0を仮定。AS性は不要。Dの階数だけでは共通欠落空間次元やAS性を決めない。 |
| MOD-037 | D階数3の試験点はYに属しX3正則21。自身もKoszul AS正則。 | `prop:moduli-singular-rank-three-in-y`、`prop:moduli-three-square-boundary`。前者の明示エタール曲線・固定Gram minor−1/2・Θ39と、後者の三平方族(i,i,i)への明示同型・完全交差証明を分離する。 |
| MOD-038 | 半単純三対一・c=0層の中心性と純W反転偶性は自動。42係数で全層を表示し、D可逆の全像⊂Y∪Z_zb。 | `prop:moduli-semisimple-full-coefficient-cover`。巡回70係数・線型条件rank28・全核42列。有限Frobenius条件をAS十分性には使わない。 |
| MOD-039 | 三平方族は全許容係数でKoszul AS正則、F=g=0、D階数3。飽和像閉包T3は既約18次元でYに含まれる。 | `prop:moduli-three-square-boundary`。色コサイクルと四二次完全交差、全同型・Aut次元1、既認定点のX3正則性。有理同型商次元3・GL4商スタック次元2。 |
| MOD-040 | 二平方横断族は全許容係数でKoszul AS正則。既約19次元像T2はT3を含みYに入る。二平方横断の表示域u≠0で共通欠落空間2、D階数4または3。 | `prop:moduli-two-square-boundary`。既存全係数正則性・全同型定理、u=0の三平方境界、η=1+(a+b)cによる階数分岐。一般Aut1・有理同型商4・GL4商スタック3。T3/T2をambient成分へ加算しない。 |
| MOD-041 | 階数5試験点は指数増大し非AS、元代数と実14641 Frobenius双対は非Koszul。一方Y内のX3正則21次元点。 | `prop:moduli-singular-rank-five-nonkoszul`。実中心商B⊕Bv、六簡約・全17重なり・自由二生成部分代数、全256係数のSchur退化・端点Gram minor4。 |
| MOD-042 | F=g=0の全AS関係像の閉包は既約18次元のT3に一致する。 | `prop:moduli-singular-rank-zero-in-y`。d_*≠−1の全apolar候補を対角源へ変形し、三平方族への六関係変換でT3包含。d_*=-1は実二次双対の全次数非消滅から除外。 |
| MOD-043 | 階数3具体点に対する分類に依存しないKoszul AS4証明。 | `lem:moduli-finite-koszul-filtration`, `prop:moduli-singular-rank-three-as`。実双対の12右イデアルとQQ(i)上の全次数コロン、Torの二重帰納。 |
| MOD-044 | 全D特異層の中心商はHilbert列(1,3,2)、交換子像rankC。水平二関係へ還元。 | `prop:moduli-singular-central-reduction`、`cor:moduli-rank-two-seven-input-cover`。p∉U2+V2とFrobenius対合。rankC2の七入力Gram被覆は全層を覆う。 |
| MOD-045 | rankC=1、detK≠0の実双対有限な全候補⊂T2。全AS点へ適用可能。 | `prop:moduli-rank-one-nondegenerate-in-t2`。平方鉛筆障害、既約12係数源と19次元像比較、Δ=0のWitt変形。特異Kを含む全像はMOD-047。 |
| MOD-046 | rankC=2、rankD=5の実双対有限な全候補⊂Y。全AS点へ適用可能。 | `prop:moduli-missing-line-nondegenerate-smoothing`。全係数Schur平滑化、κ=0平方関係、H階数1とP(s,s)=0も処理。D階数四を含む全像はMOD-048。 |
| MOD-047 | rankC=1の実二次双対有限な全候補⊂T2。そのAS関係像の閉包はT2。 | `cor:moduli-rank-one-full-in-t2`、`prop:moduli-rank-one-degenerate-in-t2`。特異Kでの非退化Q2、平方鉛筆障害、二段のWitt対合変形、有限双対の開条件。 |
| MOD-048 | rankC=2の実二次双対有限な全候補⊂Y。P(s,s)やK,Dの追加非退化仮定はない。 | `cor:moduli-rank-two-full-in-y`。`lem:moduli-rank-four-normal-form`、二元M特異の平方障害、非等方可逆KのD階数五への変形、等方枝の有理変形、MOD-046。 |
| MOD-049 | 非零半単純反転奇作用素Nの重複度(1,3)、c(R)=0となる全AS関係像の被約閉包はY∪Z_zb。二成分の次元は21・19。全有限実二次双対候補も同じ和集合に入る。 | `thm:moduli-semisimple-layer-exhaustion`。42係数の全域被覆、D可逆全像、MOD-042・047・048、Y/Z_zb内の同層の稠密AS源。成分数へ重複加算しない。 |
| MOD-050 | 負恒等・一交換子・半単純(2,2)型の通常両表の全飽和像閉包は18次元成分Z22。一般Aut1・有理同型商3・GL4商スタック2。 | `thm:moduli-semisimple-two-two-component`、`prop:moduli-semisimple-two-two-source-closure`。全係数AS入力、滑らか既約5次元源、固定minor−2λ、Θ42・飽和微分18、α/γ零境界とt=0全点の有理変形。 |
| MOD-051 | 同層の全相対Autを分類。第一源10成分、第二源8成分。全通常twist飽和像の次元は18で、18次元像成分はZ22のみ。 | `prop:moduli-sem22-full-relative-aut`、`cor:moduli-sem22-relative-aut-components`、`prop:moduli-sem22-full-twist-dimension-bound`。内在的8置換、全係数残余、3次元正規化トーラスとH倍率による自由4次元ファイバー。 |
| MOD-052 | 例外トーラスの4枝はB_i(z,1)の同じ15次元成分Z_tor,22を与える。一般Aut2・有理同型商1・GL4商スタック−1。 | `thm:moduli-sem22-torus-component`。全係数twist・基底変換、全z≠0のAS性、真の中山diag(−z⁻²,−z²,−z⁻²,−z²)、detν=1、QQ(i)でΘ45・飽和微分15。 |
| MOD-053 | 共通signと追加有限対角signの全像はZ22、第二表のc=(xq)(yp)の全像はZ_sec。 | `thm:moduli-semisimple-two-two-component`、`lem:moduli-sem22-additional-diagonal-in-z22`、`prop:moduli-semisimple-two-two-boundary-swap`。全六関係の同型、巡回割線の必要正規形と既約源の稠密開による閉包包含。 |
| MOD-054 | 第一表a=(xy)(pq)の17次元既約像W_aと、他の72成分との非包含。 | `prop:moduli-sem22-residual-image`、`cor:moduli-sem22-additional-component-exists`。(AX6)の正則点における成分の一意性が一括して非包含を与える。含有成分の正確な決定はMOD-056。 |
| MOD-055 | 第二表A=0のb=(xp)(yq)両符号枝の全像閉包は16次元CY成分Z22,CY。一般Aut1・有理同型商1・GL4商スタック0。 | `thm:moduli-semisimple-two-two-boundary-component`。全係数twistと正規化、a=uvの滑らかなGm源、全a≠0で真の中山I、a=6のQQ(i)上でμ44・Θ44・軌道15・飽和微分16。 |
| MOD-056 | **一意な19次元成分Z_ax、W_a⊊Z_axの余次元2。** | `thm:moduli-matching-axes-component`。全係数Koszul族の滑らか既約五次元源、W_a(3,1,2,7)との全256トップ係数同定、μ44・Θ41・O15・P5・OP19。局所正則性から全W_aの包含と一意性。一般Aut1・有理同型商4・GL4スタック3。 |
| MOD-057 | 横断する因子軸の全候補像⊂Z∞、その全AS像閉包=Z∞。 | `prop:moduli-transverse-axes-infinity`。既約五次元源、全候補X3所属、既知S∞正則点、μ44・Θ43・O15・P5・OP17。全候補AS性は主張しない。 |
| MOD-058 | 重根二曲線の全係数像⊂Z∞。U²=W²=Z(E)₂・中心二次元の全AS像閉包=Z_ax∪Z∞。 | `prop:moduli-tangent-binary-infinity`。二元積の変形、エタールな平方根、混合Schur恒等式、端点一致、一般の四因子軸分離。中心二元核の一次元積は範囲外。 |
| MOD-059 | **中心二元核第二型の17次元成分Z_cb。** | `prop:moduli-quadratic-obstruction-bound`、`thm:moduli-central-binary-second-component`。μ44・Θ42・O15・P3・OP17。全一次部零のSchur行に二次係数−4500、42式の形式消去で局所次元17。原典全源の既約性によりλ²+1=0境界も包含。一般Aut1・商2・スタック1。この点での局所一意性と二重構造は下記の巡回接空間計算による。 |
| MOD-060 | 中心二元核第一型の全像⊂Z∞、像閉包15次元。 | `prop:moduli-central-binary-first-infinity`。全係数の中心積変形、エタール平方根、固定minor−(1−s²f₊f₋)²、256端点係数。m=0・F=0も源の既約性で含む。一般Aut2・商1。 |
| MOD-061 | **半単純(2,2)・c=0全AS通常像閉包=Z_ax∪Z∞∪Z_cb、次元19・17・17。** | `cor:moduli-sem22-zero-full-layer`。原典DOUBLE_AXESの全被覆とMOD-056–060。Q_Wの退化排除、平面交換、F=0、λ²+1=0を含む。全自己同型twist像の分解ではない。 |
| MOD-062 | 負恒等・混合階数四の全通常像の五成分分解。冪零二ブロックの全点で唯一の含有成分は Z_ax。 | `cor:moduli-mixed-four-full` |
| MOD-063 | CY二交換子の全通常像は13・14次元の二閉包。自己同型による一回のtwistの全像次元は16。 | `thm:moduli-cy-two-ordinary-closure` |
| MOD-064 | 共有平方二射影は18・17・17次元の三つの通常像閉包を持ち、後二つは全AS成分。 | `thm:moduli-cy-shared-square` |
| MOD-065 | 二重分裂の三・四交差および体積1/8の対角二交差を19・17次元の二成分が尽くす。 | `thm:moduli-cy-double-split-cross-support` |
| MOD-066 | 共有平方18次元像と非共有二平方交差表は19次元の分解四交差成分に入る。 | `cor:moduli-cy-shared-square-boundary` |
| MOD-067 | 零交換子・混合階数五の二次二表は一つの18次元既約閉包を持つ。 | `prop:moduli-mixed-five-two-squares-closure` |
| MOD-068 | 釣合い三固有値の四成分表の全AS通常像閉包は19次元の成分。 | `cor:moduli-mixed-five-balanced-all` |
| MOD-069 | 四つの xp 表の通常像閉包は15次元。唯一の含有成分は17次元の Ore 族。 | `thm:moduli-mixed-five-xp-carrier` |
| MOD-070 | 四表の q 符号 twist の唯一の含有成分は18次元。 | `thm:moduli-mixed-five-xp-positive-carrier` |
| MOD-071 | Jordan十三表の通常閉包は18・15次元の二成分。前者を含む成分は釣合い族、後者を含む成分は Ore 族に限る。 | `cor:moduli-mixed-five-jordan-all` |
| MOD-072 | 片外側の通常像は等方18次元成分と非等方17次元因子。対角体積零で16次元成分を認定した。 | `thm:moduli-cy-single-external` |
| MOD-073 | 三・四交差と対角二交差の全通常像は19・17・16・14次元に分解する。14次元軌道の全twistは15次元成分。 | `cor:moduli-cy-three-four-and-diagonal` |
| MOD-074 | 非共有平方の横断純外側枝を等方成分または可換平面 Ore 成分へ含める。 | `prop:moduli-cy-external-square-deformation` |
| MOD-075 | 位数3・5のClifford自己同型からそれぞれ18・16次元の成分を認定。 | `thm:moduli-clifford-three-five-twists` |
| MOD-076 | 冪零二ブロックの任意有限回の自己同型twistは二回以内で得られる。 | `cor:moduli-nil22-all-iterated` |
| MOD-077 | 位数10・全支持の三曲線はいずれも16次元成分。第一曲線は Clifford twist と一致 | `cor:moduli-order-ten-dense-components` |
| MOD-078 | 三支持の通常像全体は釣合い族内の一つの十八次元既約因子。 | `thm:moduli-mixed-five-three-entry-complete` |
| MOD-079 | xp四表の特殊係数を含む一回の全自己同型 twist 像閉包は六つの十六次元既約集合。 | `thm:moduli-mixed-five-xp-all-twists` |
| MOD-080 | 単一平方項の Ore 族は十七次元成分。 | `thm:moduli-mixed-five-xp-single-tail` |
| MOD-081 | CY一交換子二重分裂射影の全通常像閉包は次元19,18,17,17,16,14の六成分。 | `thm:moduli-cy-double-split-full-ordinary` |
| MOD-082 | 原始四乗根二重固有平面の非交換割線の全通常像は三つの十六次元全 AS 成分を与える。 | `thm:moduli-quarter-secants` |
| MOD-083 | 有限射影群の開部分で真の中山スペクトルは局所定数。正次元部分は六トーラスと四単冪群の固定関係平面で覆われる。 | `thm:moduli-stabilizer-cover` |
| MOD-084 | 真の中山位数5・10の四単根型の全通常像閉包はそれぞれ35・44個の相対既約成分。有限射影群を持つ20個を新たに全AS成分と認定。 | `thm:moduli-five-ten-supports` |
| MOD-085 | 原始四乗根二重固有平面の混合階数二は全通常像四成分。交換割線の全 twist は一つの15次元成分。 | `thm:moduli-quarter-tangent-points` |
| MOD-086 | 零支持で内部対合がともに非零の全通常像は16次元。含有成分は一般化 Weyl 表の17次元 twist 閉包に限る。 | `thm:moduli-mixed-five-even-weyl` |
| MOD-087 | 半単純補面の四支持の全 AS 通常像閉包は一つの19次元成分。 | `cor:moduli-mixed-five-four-support-complete` |
| MOD-088 | xp四表の全特殊自己同型を含む六枝は四成分に入る。非共鳴の主三重 Jordan 型の通常像二枝の包含先も決定。 | `thm:moduli-mixed-five-xp-exceptional-carriers` |
| MOD-089 | 位数5・10の全支持の通常像の含有成分を与える。非剛性の七つのトーラス拡張では一つが既認定単一平方成分と一致。 | `thm:moduli-five-ten-diagonal-carriers` |
| MOD-090 | 有限射影群の開では真の中山スペクトルは49候補、円分共役28軌道に限られる。 | `cor:moduli-finite-projective-spectra` |
| MOD-091 | 位数7・14・20・28の十スペクトルの全通常像は94相対成分。全AS成分は各15次元の16軌道のみ。 | `thm:moduli-three-cycle-and-twenty` |
| MOD-092 | 原始八乗根の四単根と三重型の有限射影群の全軌道は14個。 | `cor:moduli-eighth-finite-orbits` |
| MOD-093 | トーラス重み0124の全通常関係像は量子・単一平方・二平方の三成分で尽くす。 | `thm:moduli-torus-0124` |
| MOD-094 | 偶次数の自己対合零表に三つの相対成分。非対角・対向表から17次元の二成分を認定。 | `thm:moduli-mixed-five-even-zero-self` |
| MOD-095 | 第六形式が補面のみにある五表は15次元と17次元の二つの通常像で尽き、後者は全 AS 成分。 | `thm:moduli-mixed-five-pure-complement` |
| MOD-096 | 固定半単純中山の通常像の相対成分が全AS成分となる必要十分条件は一般射影群の有限性。 | `cor:moduli-fixed-semisimple-maximality` |
| MOD-097 | 通常Cliffordの基点なしの開部で正次元射影群を持つ部分は15次元、余次元9。 | `cor:moduli-clifford-positive-dimension` |
| MOD-098 | 位数7・14・20・28の正次元群78枝は一段 twist により四成分で尽きる。支持991は16次元。 | `thm:moduli-three-cycle-twenty-carriers` |
| MOD-099 | 原始八乗根二重固有平面の有限射影群の全軌道は四つの16次元成分に入る。 | `thm:moduli-eighth-double-plane-finite` |
| MOD-100 | 重み0123の全通常 AS 像閉包は八成分に分解する。 | `thm:moduli-torus-0123` |
| MOD-101 | Jordan補面の全正則係数の通常像・全一段 twist 像を一般化 Weyl 成分に含める。 | `cor:moduli-mixed-five-jordan-complement-weyl` |
| MOD-102 | 重み0001の全AS点は二次三次元AS基底の自己同型Ore拡大。 | `cor:moduli-torus-0001-ore` |
| MOD-103 | 重み0013の全通常像閉包は18,16,16次元の三成分。 | `thm:moduli-torus-0013` |
| MOD-104 | 重み0012の全通常像は八つの全AS成分に分解する。 | `thm:moduli-torus-0012` |
| MOD-105 | 重み0125の全通常閉包は量子成分と単一平方Ore成分の和。 | `cor:moduli-torus-0125` |
| MOD-106 | 負恒等中山・零交換子・混合階数五の全通常像は十相対成分。 | `thm:moduli-mixed-five-complete` |
| MOD-107 | 負恒等中山・一交換子・混合階数五の全通常像は五相対成分、共鳴と対向のtwistは相異なる二つの十六次元全AS成分。 | `thm:moduli-one-commutator-rank-five` |
| MOD-108 | 負恒等中山・混合階数五の全通常像は十四相対成分。 | `cor:moduli-all-minus-rank-five` |
| MOD-109 | 位数十二の有限射影群部分は全八候補のうち六つが空で、全像閉包は二つの十六次元全AS成分。 | `thm:moduli-order-twelve-hesse` |
| MOD-110 | 符号対合の可逆な割線と接線の全通常像は一つの十七次元全AS成分で、全接線像はその因子。 | `thm:moduli-signed-invertible-pencils` |
| MOD-111 | 通常Cliffordの全自己同型twistから元の関係平面と射影標識を正則に復元する。 | `thm:moduli-clifford-twist-recognition` |
| MOD-112 | 通常Cliffordの全反復twistは一回で尽き、非恒等twist像閉包の次元は二十で最高次元成分は三個。 | `thm:moduli-clifford-nonidentity-twists` |
| MOD-113 | 重み0011を既認定トーラスまたは四乗根二面の標識付きtwistへ還元する。 | `prop:moduli-torus-0011-reduction` |
| MOD-114 | 通常Clifford、一交換子、三交換子および微分Oreの一般全群を決定する。 | `prop:moduli-initial-full-automorphisms` |
| MOD-115 | 対向十五次元像の一般点を通る全AS成分は十六次元と十七次元の二つで尽きる。 | `prop:moduli-opposite-rank-five-crossing` |
| MOD-116 | 重み0112の半単純・極大トーラス次元二を符号二面の標識と支持487へ還元し、後者の全像は十五次元全AS成分。 | `thm:moduli-torus-0112` |
| MOD-117 | 固定トーラスの全通常像閉包の各相対成分は全AS関係閉包の成分である。 | `thm:moduli-torus-maximality` |
| MOD-118 | トーラス閉包を除けば単冪固定層の相対成分の真の延長先は厳密に大きなJordan型で検出できる。 | `cor:moduli-unipotent-maximality-order` |
| MOD-119 | 二変数二次導分と剪断Ore文字の全通常像は量子成分内の十七次元閉包を持ち、その含有成分は一意。 | `lem:moduli-binary-derivation-smoothing` |
| MOD-120 | 重み0001の十七次元成分はスカラー・巡回Sklyanin–Oreと単一平方の三個で尽きる。 | `thm:moduli-torus-0001-seventeen` |
| MOD-121 | 正則単冪標識の稠密部分をスカラー中山の四つの射影線形空間内に還元し、飽和像の次元上界23・21を得る。 | `prop:moduli-unipotent-regular-sources` |
| MOD-122 | 正則単冪を保つスカラー中山の全ASトップの最高部は交代体積であり、非CYの三スカラーを排除する。 | `thm:moduli-regular-unipotent-top` |
| MOD-123 | 正則単冪中山の全通常像は四つの15次元相対成分で尽き、第二行は全AS成分である。 | `thm:moduli-regular-unipotent-cy-component` |
| MOD-124 | 正則単冪中山の全通常同型と全自己同型群を四つの互いに交わらない表示で決定した。 | `cor:moduli-regular-unipotent-cy-orbits` |
| MOD-125 | 位数六・四単根の有限射影群開部は六つの15次元軌道成分で尽きる。 | `thm:moduli-six-simple-spectra` |
| MOD-126 | 位数六の重根三スペクトルのうち通常Clifford基底からの有限群部分は既認定の一成分に尽きる。 | `cor:moduli-six-repeated-clifford` |
| MOD-127 | 量子三空間の全自己同型Ore拡大の通常像は三つの相対成分を持ち、巡回像を含む全AS成分は一意。 | `prop:moduli-quantum-base-ore` |
| MOD-128 | 正則単冪第一枝は支持1983成分の因子で、その一般点を通る全AS成分はこれに限る。 | `thm:moduli-regular-unipotent-1983` |
| MOD-129 | 正則単冪第三枝の全係数は量子成分に入る。 | `prop:moduli-regular-unipotent-third-quantum` |
| MOD-130 | 正則単冪第四枝を単一平方・単一積の両成分に含め、正則単冪型から生じる全AS成分の判定を完結した。 | `prop:moduli-regular-unipotent-ore` |
| MOD-131 | 重み0112の全通常像は十二の全AS成分で尽き、交差積の二族は相異なる十六次元成分である。 | `thm:moduli-torus-0112-complete` |
| MOD-132 | 重み0112の三固有値・非半単純中山型は量子、単一平方、単一積の三成分の和に入る。 | `cor:moduli-torus-0112-jordan` |
| MOD-133 | 位数三中山・有限射影群のうちCY中心拡大αからの全通常像は18,16,16次元の三成分である。 | `thm:moduli-three-central` |
| MOD-134 | 位数三標識のCY微分Ore大交換子層の有限射影群開部は同一18次元成分の二つの滑らかな軌道で尽きる。 | `cor:moduli-three-differential` |
| MOD-135 | 退化三次を含むCY中央終端の六関係が独立な全域の通常像閉包はZ_ceに一致する。 | `prop:moduli-central-terminal-ordinary` |
| MOD-136 | 重み0011の極大トーラス次元三以上は0011・0112の同時標識と一致し、通常像閉包は四成分。 | `cor:moduli-tori-0011-0112` |
| MOD-137 | 位数六・重根の有限群開部で負恒等基底の混合階数五・六はともに空である。 | `prop:moduli-six-high-mixed` |
| MOD-138 | 連結成分に属する非スカラー半単純標識のtwistは正次元射影群を持ち、素数位数標識には成分群の可除性が必要。 | `lem:moduli-connected-marking` |
| MOD-139 | CY二交換子の全係数で奇数射影位数の標識は有限射影群のtwistを与えない。 | `cor:moduli-three-two-commutators` |
| MOD-140 | 正則単冪第三枝を含む17次元以上の全AS成分は量子成分に限る。余剰二方向の障害を同時に評価した。 | `prop:moduli-regular-unipotent-third-local` |
| MOD-141 | 重み0011・両平面反対固有値・極大トーラス次元二の全通常像を四成分で尽くし、E族を15次元全AS成分と認定した。 | `thm:moduli-torus-0011-opposite` |
| MOD-142 | 重み0011の残りを標識付き三終端の全自己同型による逆twistへ還元した。 | `cor:moduli-torus-0011-three-terminals` |
| MOD-143 | 真の中山の単冪部が(3,1)のトーラス部分は二つの16次元相対成分で、各一般点の包含先は量子または単一平方成分に限る。 | `thm:moduli-jordan31-torus` |
| MOD-144 | 位数六・重根の有限群開部では負恒等逆基底の混合階数四も排除され、残る階数は零と三だけである。 | `prop:moduli-six-mixed-four` |
| MOD-145 | 一定縮約階数の巡回四次形式族ではAS点は開で、既約な源の一つの全次数Koszul点から全像の閉包包含が従う。 | `prop:moduli-apolar-open` |
| MOD-146 | 各標準AS点における被約関係閉包の芽は固有四次直線を回収して一定階数の巡回係数空間で計算できる。 | `cor:moduli-apolar-incidence` |
| MOD-147 | 重み0011で二面の半単純中山の積が負一なら非半単純な逆twistを含め三成分で被覆される。 | `thm:moduli-torus-0011-primitive` |
| MOD-148 | 二面のちょうど一方で固有値が対向する0011残部から十五次元成分を得る。 | `thm:moduli-torus-0011-one-opposite` |
| MOD-149 | 位数六重根の反転偶基底で交換子一と三は各一つの十六次元成分、交換子四は空。 | `thm:moduli-six-even-markings` |
| MOD-150 | 反転偶二交換子の包含直線・階数四の全通常像は十七次元成分で、割線は有限群開に現れない。 | `prop:moduli-six-even-pencils` |
| MOD-151 | 反転偶二交換子の接線は位数六の二つの十六次元成分を与える。 | `thm:moduli-six-even-tangent` |
| MOD-152 | 位数六重根の反転偶で正交換子数の全有限群像は五成分で尽き、包含線の階数三は十七次元成分に属する。 | `cor:moduli-six-even-complete` |
| MOD-153 | 位数六重根・混合階数三の冪零零交換子基底は二つの十六次元通常像に尽きる。 | `prop:moduli-six-nil-three` |
| MOD-154 | 上の二つの冪零閉包を通る全体成分は共通の十七次元成分一つである。 | `thm:moduli-six-rank-three-component` |
| MOD-155 | 零水平ブロックの負恒等基底を持つ位数六重根の全有限群像は一般射影群が位数六の十七次元成分である。 | `thm:moduli-six-zero-bracket` |
| MOD-156 | 一交換子CY基底は有限射影群の位数三真中山を生じない。 | `prop:moduli-three-one-commutator-exclusion` |
| MOD-157 | 零交換子CY基底に由来する位数三の全有限群通常像は二つの例外Sklyanin軌道である。 | `thm:moduli-three-zero-commutators` |
| MOD-158 | 負符号の単冪型(3,1)では既認定トーラス被覆の外に残る基底を零交換子・混合階数五の三表に絞り、これらも含め全係数を三つのトーラス層で被覆した。 | `prop:moduli-jordan31-minus-reduction` |
| MOD-159 | 有限射影群の位数六重根、混合階数三・半単純三対一の双対中心線が非自明指標なら十五次元の二つのOre軌道成分で尽きる。 | `thm:moduli-six-ternary-simple-centre` |
| MOD-160 | 全AS成分は局所閉な一つの巡回係数空間のKoszul点を含む既約成分と一対一に対応し、非対角barホモロジーには一様な有限打切りが存在する。 | `cor:moduli-apolar-cutoff` |
| MOD-161 | 中心二元核第二型の認定点では必要条件スキームの完備局所環が滑らかな十七次元芽の二重構造であり、Z_cbがこの点の唯一の全AS成分である。 | `prop:moduli-central-binary-double` |
| MOD-162 | 位数三の非等方三交換子基底の全有限群像を十七次元三成分と十五次元二成分で尽くした。 | `thm:moduli-three-nonisotropic` |
| MOD-163 | 位数三の有限射影群通常像の既約成分を全十個と確定した。 | `cor:moduli-order-three-complete` |
| MOD-164 | 位数六・混合階数三・零交換子の全域は二つの十七次元成分と二つの十五次元成分に尽きる。 | `thm:moduli-six-ternary-fixed-centre` |
| MOD-165 | 位数六・混合階数三・正交換子の全有限群像は二軌道で、いずれもZ6,zbだけに含まれる。 | `thm:moduli-six-positive-commutators` |
| MOD-166 | 位数六の有限射影群通常像は重根十、四単根六の全十六成分で尽きる。 | `cor:moduli-order-six-complete` |
| MOD-167 | CY二面型では全係数で両純関係が非退化で、両向きの混合関係はともにグラフである。 | `prop:moduli-torus-0011-cy-singular` |
| MOD-168 | 二面のスカラー半単純部の積が一の全逆twistを一つの直交共役方程式で記述し、通常像閉包の次元を十六と決定した。 | `thm:moduli-torus-0011-cy-mobius` |
| MOD-169 | 直交共役方程式の放物型は単冪標識を含め量子トーラス成分または二つの長さ二の鎖を持つ枝の閉包に入る。 | `prop:moduli-torus-0011-cy-parabolic` |
| MOD-170 | 余剰接次元が一の滑らかな族に沿って持続する接方向と非零二次障害から、局所一意性および必要条件スキームの二重構造が従う。 | `cor:moduli-excess-one-double` |
| MOD-171 | 重み0011の全許容係数、特殊標識と全逆twistの通常像閉包は十九の全AS成分で尽きる。 | `thm:moduli-torus-0011-complete` |
| MOD-172 | 局所閉な被約AS関係空間において普遍二次代数は次数ごとに局所自由で、被約有限型基底上の通常の次数付き同型のモジュライを与える。 | `cor:moduli-reduced-flat-family` |
| MOD-173 | Hilbert級数(1+t)^4の全次数付きFrobenius代数でKoszul性は構造定数の有限個の階数条件と同値であり、BILN Question 2.13の存在の問いを有限終端被覆から解く。 | `thm:moduli-frobenius-koszul-open` |
| MOD-174 | 符号三重の有限群全通常像は正側十二成分、負側九成分で、それぞれ一つの十五次元軌道を新たに認定した。 | `thm:moduli-triple-signed-finite` |
| MOD-175 | 符号二平面・奇関係二本の全有限群通常像は18,17,16次元の三成分で尽きる。 | `thm:moduli-signed-two-odd` |
| MOD-176 | 符号二平面・奇関係四本の全有限群通常像は十八次元成分一つである。 | `thm:moduli-signed-four-odd` |
| MOD-177 | 中山(1,1,−1,−1)の有限群通常像を18,18,17,16次元の四成分で尽くした。 | `cor:moduli-signed-balanced-complete` |
| MOD-178 | 三重の原始四乗根の有限群通常像は各向きで十五次元六成分と十六次元一成分である。 | `thm:moduli-quarter-triple-finite` |
| MOD-179 | 二つの原始四乗固有平面を持つ全有限群通常像は十六次元五成分と十五次元十四成分で尽きる。 | `thm:moduli-quarter-flag-components` |
| MOD-180 | 有限射影群の四十九候補中、非スカラースペクトル四十五種の極大閉包と被覆をすべて決定し、残りを四スカラーに限った。 | `cor:moduli-only-finite-scalar-left` |
| MOD-181 | 正符号単冪(3,1)の全通常像は十七次元一つ・十六次元五つの相対成分で尽きる。十七次元像の包含先はZ_xp+に限る。 | `thm:moduli-jordan31-cy` |
| MOD-182 | 滑らかな平面三次の三元巡回基底からの全Ore拡大を五成分で尽くし、楕円反転の十六次元成分を認定した。 | `thm:moduli-torus-0001-elliptic` |
| MOD-183 | Iyudu–Shkarinの三元巡回P2–P8の退化係数を特殊自己同型の全Ore像込みで被覆した。 | `prop:moduli-torus-0001-cyclic-boundary` |
| MOD-184 | 三生成元T12–T15の全Ore拡大は十五次元十四成分。うち四つは既知Clifford–Ore成分である。 | `thm:moduli-ore-exceptional-four` |
| MOD-185 | 正符号中山単冪(3,1)の第二行は十六次元の全体成分。余剰二方向の横断切片は標数101で長さ九。 | `thm:moduli-jordan31-cy-second` |
| MOD-186 | T16–T18の全Ore拡大は六成分で、十六次元二つ・十五次元二つを新たに認定した。 | `thm:moduli-torus-0001-last-three` |
| MOD-187 | 三元T2–T11の全Ore拡大を被覆し、T2の反対角標識の十五次元成分を認定した。 | `thm:moduli-torus-0001-twisted-rows` |
| MOD-188 | 重み0001の全通常像の閉包は三十成分。これにより六つの重みで全トーラス通常像を被覆した。 | `cor:moduli-torus-0001-complete` |
| MOD-189 | 非スカラートーラスを持つ全点の被約閉包は63個の全AS成分。次元18,17,16,15に各2,7,19,35。 | `cor:moduli-torus-total` |
| MOD-190 | 有限群の四スカラーの全体成分は三つの対称・交代線形切断に還元され、二原始根の全体成分は反対代数で対をなす。 | `prop:moduli-finite-scalar-sections` |
| MOD-191 | 正符号単冪(3,1)の第一・第三行はY956、第四行はY953に含まれ、(3,1)の全係数が既認定成分で尽きる。 | `prop:moduli-jordan31-cy-torus-limits` |
| MOD-192 | 有限群で中山が非スカラーの全体成分は159個。トーラス側と合わせて222個で、残差はスカラー有限群と非トーラス単冪に限られる。 | `cor:moduli-residual-count` |
| MOD-193 | 固定半単純基底の全単冪twist像は一つの既約閉包を持ち、一般の最大Jordan型の像で得られる。 | `prop:moduli-unipotent-fibres` |
| MOD-194 | 長い単冪鎖を持たない残部の最大単冪Lie代数は積零の矩形部分空間か外積代数の左正則表現に限る。 | `prop:moduli-square-zero-maximal-unipotent` |
| MOD-195 | 外積代数のHeisenberg作用を持つCY基底は多項式と一中央平方の二型であり、両者は正則Jordan導分を持つ。 | `lem:moduli-square-zero-heisenberg-cy` |
| MOD-196 | 残る三つの巡回指標でHeisenberg作用を持つ半単純基底のAS点は存在しない。 | `cor:moduli-heisenberg-all-scalars` |
| MOD-197 | 短い単冪型で寄与し得る最大単冪作用を十一の積零線形空間に限定した。 | `cor:moduli-eleven-unipotent-spaces` |
| MOD-198 | 三つの全矩形作用は長い鎖または既知の微分Ore成分に入る。短い単冪型による追加成分を調べる作用は一般階数二が五表、階数一が三表。 | `prop:moduli-full-translation-blocks` |
| MOD-199 | 二つの行列超平面表の半単純基底はCYに限られ、先頭テンソルは交代体積である。 | `cor:moduli-hyperplane-translation-sign` |
| MOD-200 | 二つの行列超平面の八変数Schurイデアルを決定し、全AS点を長い単冪鎖で被覆した。追加成分を調べる最大単冪作用は六表で、いずれも次元二以下である。 | `prop:moduli-short-hyperplanes-closed` |
| MOD-201 | 共通核二次元剪断の全標識は21、18、17次元の三つの相対成分で尽き、反射付き微分Ore像は新しい18次元全体成分である。 | `thm:moduli-common-kernel-pencil` |
| MOD-202 | 共通像二次元剪断の全AS基底は三段鎖を持つ。 | `prop:moduli-common-image-plane` |
| MOD-203 | 対角鉛筆のスカラー半単純基底上の全標識は0001と0011の既認定成分で覆われる。 | `thm:moduli-diagonal-pencil` |
| MOD-204 | 対角鉛筆の非スカラー基底の全標識の閉包は16次元でZqに一意に含まれる。 | `prop:moduli-short-diagonal-nonscalar` |
| MOD-205 | 非スカラー半単純基底の二本同時剪断の全通常像はZqとY956内の二つの16次元相対成分で尽きる。 | `prop:moduli-short-rank-two-nonscalar` |
| MOD-206 | Jordan鉛筆の全AS点と全標識は二つのOre表示から既認定のトーラス成分へ変形する。 | `thm:moduli-short-jordan-pencil` |
| MOD-207 | 真の中山が非半単純で唯一の固有値が−1または原始四乗根の全通常像を被覆し、原始四乗根ごとに一つの16次元成分を認定した。 | `thm:moduli-short-scalar-spectra` |
| MOD-208 | 固有値重複度3+1で階数一の単冪部を持つ全通常像はZqとY953で覆われ、両方が必要である。 | `thm:moduli-subregular-triple` |
| MOD-209 | 単一固有値+1の階数一剪断の全外側型を被覆し、一般のP型の唯一の包含先は18次元のZxp+と定めた。 | `prop:moduli-jordan211-positive-outer` |
| MOD-210 | 曲率付き三変数型をSklyanin上のスカラーOre成分へ変形し、単一固有値の(2,1,1)型の全通常像を被覆した。 | `cor:moduli-single-eigenvalue-transvection` |
| MOD-211 | 零交換子CY・有限射影群の四単純基点は四つ、基点なしは二つの全体成分で尽き、うち四つを新たに認定した。 | `thm:moduli-cy-zero-four-points` |
| MOD-212 | 正符号Jordan二鎖の対称先頭S1,S2は二平面の合流で既認定の二つの16次元成分に入る。 | `prop:moduli-jordan22-symmetric-limits` |
| MOD-213 | 正符号Jordan二鎖の交代先頭の全行を被覆し、残る一係数族を三段鎖第二行へ変形した。 | `prop:moduli-jordan22-alternating-limit` |
| MOD-214 | 二固有平面のうち一方に短鎖を持つ真の中山の全係数をトーラス成分で被覆した。 | `thm:moduli-single-jordan-two-planes` |
| MOD-215 | 三つの固有値を持つ非半単純中山の全AS点を被覆し、三次指標付き微分Ore族を17次元全体成分と認定した。 | `thm:moduli-jordan211-three-eigenvalues` |
| MOD-216 | 非トーラス・正次元の一般射影自己同型群をもつ全体成分は全七個で尽きる。 | `thm:moduli-all-unipotent-components` |
| MOD-217 | 真CYで交換子零の有限射影群開部は全六成分。重複基点の全通常像を四単純基点からの明示変形で被覆した。 | `thm:moduli-cy-zero-finite-complete` |
| MOD-218 | 真CY有限射影群の全係数・全交換子数を被覆し、相異なる全十四成分を決定した。 | `thm:moduli-cy-finite-complete` |
| MOD-219 | 有限群のスカラー原始四乗根層で非零の巡回三次縮約を持つ通常像の閉包は各符号で一つの18次元全体成分。 | `thm:moduli-primitive-cyclic-contraction` |
| MOD-220 | 負恒等の混合階数六には全点でトーラスが作用し、階数四以上・有限射影群の全体は十一成分で尽きる。 | `prop:moduli-minus-high-mixed-total` |
| MOD-221 | 負恒等反転偶・三交換子はZ3、四交換子はZ∞の16次元因子に入り、一般点の包含先も唯一である。 | `thm:moduli-klein-limits` |
| MOD-222 | 一交換子反転偶は中心乗法の階数降下を含め全点が24次元成分に入り、標識境界は23次元。 | `thm:moduli-one-even-marked` |
| MOD-223 | 二交換子反転偶の巡回割線・高階数接線・中心乗法階数四の包含直線を、同一母線族でZsecに特殊化した。 | `prop:moduli-even-secant-ruling` |
| MOD-224 | 二交換子反転偶の二つのClifford対合型と接線の異なる二因子型をZsecに含めた。 | `cor:moduli-two-clifford-ruling` |
| MOD-225 | Klein割線の分解可能混合核の通常像閉包はZsec内の22次元因子で、一般点の包含先は一意。 | `prop:moduli-even-secant-one-zero-limit` |
| MOD-226 | 負恒等・二交換子・混合階数三は17次元の星型全体成分と別の15次元部分像の和で尽きる。 | `thm:moduli-two-commutator-star` |
| MOD-227 | 低階数Klein接線は重因子も含め全点がZsecに入り、21次元の既約閉包となる。 | `prop:moduli-even-tangent-double-factor` |
| MOD-228 | 負恒等の反転偶の全普通像は相対五成分。二交換子は全点がZsecへ入りこの閉包に等しい。 | `cor:moduli-minus-even-all` |
| MOD-229 | 混合階数三・零交換子の全通常像閉包は21、19次元の二成分のみ。冪零型をW0と同定した。 | `thm:moduli-minus-mixed-three-zero` |
| MOD-230 | 負恒等・一交換子星型で二方向結合の全てが十九次元全体成分を与える。 | `thm:moduli-one-commutator-graph` |
| MOD-231 | 負恒等・混合階数三の一交換子通常像の相対三成分を完全に決定した。 | `thm:moduli-star-graph-boundaries` |
| MOD-232 | 負恒等で一般射影群が有限の成分は二十で尽きる。総数は263+2sᵢ。 | `cor:moduli-minus-finite-complete` |
| MOD-233 | 原始四乗根の二重点における二つの有限射影群の行を含む全体成分を認定した。 | `thm:moduli-primitive-double-components` |
| MOD-234 | 階数一釣り合いの全五表は一つの対称二項形式の核束に含まれ、十八次元成分に稠密。 | `cor:moduli-primitive-b1` |
| MOD-235 | 巡回縮約成分と二点の平方が消える一つの係数空間で原始スカラー有限射影群の全域を被覆する。 | `cor:moduli-primitive-two-mark-cover` |
| MOD-236 | 原始四乗根の釣り合い非退化二点の第一形式は全標識で既約な十八次元全体成分。 | `thm:moduli-quarter-first-component` |
| MOD-237 | 横断する正比率親の六語が非退化な全点を五変数の多項式グラフに還元し、差射影も第一形式に包含。 | `prop:moduli-quarter-transverse-parents` |
| MOD-238 | 釣り合い非退化二点の有限群像は十八次元と十六次元の二つの相対成分。 | `thm:moduli-quarter-balanced-boundaries` |
| MOD-239 | 原始スカラーで正交換子かつ有限射影群の全四行を被覆し六辺十六次元成分を認定。 | `thm:moduli-primitive-positive-commutators` |
| MOD-240 | 平面内四基点の全有限群像が十六次元全体成分である。 | `thm:moduli-quarter-planar-four` |
| MOD-241 | 三基点旗の五表は二つの基点の合流による十七次元の一既約閉集合。 | `prop:moduli-quarter-three-flags-coalesce` |
| MOD-242 | 非一様な二被約基点の全表示をCとWの二成分で被覆した。 | `cor:moduli-quarter-nonuniform` |
| MOD-243 | 三単純基点の補空間の二行は全係数で第一形式の成分に入る。 | `cor:moduli-quarter-three-lambda` |
| MOD-244 | 正次元基点、長さ四の全行と三基点旗・一変数残表の成分所属を決定した。 | `cor:moduli-quarter-large-base-carriers` |
| MOD-245 | 釣り合い特異型の二被約基点の両表示は全係数で第一形式の成分に入る。 | `cor:moduli-quarter-b2s-entire` |
| MOD-246 | 非釣り合い二重根鉛筆の零補正点は十五次元全体成分の稠密軌道。 | `prop:moduli-quarter-u21-rigid` |
| MOD-247 | 非釣り合い二重根鉛筆のab補正点は主曲線の無限遠極限。 | `cor:moduli-quarter-u21-ab-limit` |
| MOD-248 | 全関係閉包は認定277成分と各符号の二つの明示的既約閉集合の和。大域最大次元24、高次元と15次元の全成分は確定。 | `thm:moduli-two-remaining-families` |
| MOD-249 | 三単根の非釣り合い二基点の主曲面は、五座標グラフから復元した有理曲線により第一形式成分の因子となる。 | `prop:moduli-quarter-intersecting-parents` |
| MOD-250 | 二重根の非釣り合い主曲線と補正点は、三次根と二次位相の同時特殊化により三単根主部の閉包に含まれる。 | `prop:moduli-quarter-u21-collision` |
| MOD-251 | 標準14641型の全AS関係六平面の被約閉包は、相異なる277成分で尽きる。各成分の一般族、全自己同型群、関係・有理商・商スタックの次元を決定した。 | `thm:moduli-complete` |

## 有限終端の成分と重複除去

FB1のε=1では α∈{±1}、β∈{±i}、ρ⁴=1 の16点、PH1では ζ²=p²=−1、h²=p⁻¹ の8点を全て扱う。全点でμrank44、Θrank45、軌道rank15を厳密に確認し、各々15次元剛性成分を得る。非同型と全Autは、真の中山の固有空間、固有空間内の一意な正規直線、関係の係数比較から証明する。根の個数だけを非同型類数とみなしたものではない。

FBの真の中山は `diag(α,α,β,−α)`、PHは `diag(1,1,1,−1)`。Type Hは FB(α,β,ρ,ε)=(1,−i,i,1) と同型で、旧H生成元を使う基底変換は `(a,b,c,d)=(iz/2,x₁+z/2,ix₃,ix₂)` である。従って16+8個の剛性成分のうち追加は23個となる。例外Sklyanin二成分の真の中山は、t²=−3、Kがx₀を固定して残りを巡回するとき、`c₊K` と `c₋K²`、`c±=(−1∓t)/2` である。スカラー因子を落とさず、行列式の原始三乗根とFBの±i、PHの−1を比較して分離する。

Clifford–Oreの8族 Cκ,ρ(s) はs≠0、κ²=−1、ρ⁴=1とし、FB表示で `(α,β,ε)=(s,κs,0)` としたものである。全sでAS正則性をOre構成から得る。真の中山は `diag(s⁻³,s,κs,−s)`、行列式は−κであり、一般点では8族間の全非同型を証明する。Q/Vの真の中山の行列式は全係数で−1なので両者と異なる。一般Aut次元2は剛性軌道の1とも異なり、全8族を追加成分として数える。

FB1・OS1・RO3の全自己同型twistの飽和像閉包は、上のFB16剛性成分とClifford–Ore8成分の和に正確に等しい。FBのε=0で特殊係数に増える自己同型も、正規直線と六関係から全て扱う。PHではγ⁴=−1、`(p,ζ,h)=(γ²,−γ²,−γ³)` に対する `diag(γ⁴,γ⁻²,1,γ)` の右twistが六つとも対称関係となり、Clifford成分へ含まれる。奇数32枝は本文(PT)の8表示 `P(P,Z,ω)`（P,Z=±1、ω²=P）へ縮約され、全非同型を証明した。偶数枝は元8点を置換する。真の中山は偶数で diag(1,1,1,−1)、奇数で−I。従って全PH1 twist部分像は正確16軌道の和、閉包の全成分は16個・全15次元である。この部分像の成分を全AS成分として重ねて加算しない。

奇数 `P(1,−1,1)` は通常Cliffordへ入り、`P(1,1,1)` は一交換子24成分へ入る。後者は本文(PC)の一変数六平面で、一般点の双対パラメータは A=c⁻²X³Y、B=cX⁴、許容域 c≠0,c⁸≠1、c=0がPH点となる。他の四軌道も具体的に包含できた。PH(1,1,−1)はKlein20へ、PH(1,−1,−1)は割線23へ一変数退化し、PH(−1,1,±i)は冪零旗19の許容点である。最後のPH(−1,−1,±i)は以下の同じ20次元既約像W₀へ入り、その包含成分は一意な21次元成分Yである。

## 全相対自己同型と部分像を決定した範囲

通常Sklyaninの係数曲面 S は α+β+γ+αβγ=0、α,β,γ∉{0,±1}。相対射影Autは四符号切断と三つの既約四重有限エタール被覆からなる七支配成分を持つ。α=β=γ、t²=−3の二点にそれぞれ32孤立点が加わる。一般の射影Autは16元、例外点では48元である。四符号枝の像は通常Sklyanin成分、三つの射影位数4枝はS∞、64例外枝はA±へ縮約される。従ってこの標準係数域の全twist像閉包は正確に四成分の和である。退化Sklyanin表示や他の終端族をここへ含めず、Klein四群によるcocycle twistと通常twistを区別する。

量子多項式環では、一次正規元の最大線型部分空間が全Autのブロック分解を与える。特殊係数の非単項自己同型も共役で単項となる元の稠密性により扱い、全通常twist像を正確に六成分へ分解する。次元は量子の18と五つの16である。五つは T、D₁,₁、D₁,₋₁、三巡回像Y₃、四巡回像Y₄。前三つは全AS関係閉包の成分だが、後二つはそれぞれ **Y₃⊊巡回Ore17、Y₄⊊S∞17** であり、全AS側の追加成分には数えない。巡回Ore自体は一般Aut次元2により通常Sklyanin・S∞・正三重CNの17次元成分と分離する。

スカラーSklyanin–Oreは、巡回Oreと同じ三次元Sklyanin基礎代数に対して自己同型をλIとした族で、別の17次元成分となる。両族の一般第一点集合は、平面上の滑らかな三次曲線と平面外の孤立点の和である。従って同型は基礎三空間とOre直線を保存し、λIとλ′Kが共役になる必要があるが、Kは非スカラーなので不可能である。一般Aut次元2により、他の三つの17次元成分とも異なる。

正三重と負三重の真の中山 `±I₃⊕(∓1)` を持つ全終端について、全自己同型の通常twist像閉包の次元は正確に18と19である。FH・CH・CN・QH・PHの特殊係数を含む有限正規化により係数次元をそれぞれ3以下、4以下へ落とし、一般像上界を使う。認定済みのCH、QH1が等号を与える。これは全相対Autや全像の成分分解の完了ではない。

## 超平面の全係数境界と特殊Aut

CH正対称はCN正17、CH負交代の各hは対応するQH4の16、CH負対称・CN負・QH3はQH1の19次元成分に入る。六経路は二種類の一変数変形にまとめられ、m≠0以外の零係数も全て含む。全文は `prop:moduli-five-boundaries`。基底変換の平方根は非零パラメータ上の有限被覆で取り、元の六平面はA1全体で独立ピボットを持つ。

QH3をm=1にすると全Autはscalarを除いて diag(η⁴,η²,1,η)、η⁸=1、a=η⁴a,d=η⁶d,l=η²l。η²=1は通常第三行の二つの18次元像Y±、η²=−1はd=l=0でQH4の二つの16次元成分となる。η²=±iはa=d=l=0に限り、(h,η)~(−h,−η)を除く正確4軌道がJη(0)である。全twist部分像の全既約成分はこの8個で、次元18,18,16,16,15,15,15,15。Y±⊊QH1の19次元成分、Jη(0)の軌道閉包⊊Jη(λ)の16次元成分であり、部分像の4軌道をambient成分へ重複加算しない。包含極大性にはAS点近傍でトップと真の中山を正則復元し、特性多項式の特殊化を用いる。

## 非等方CYと零交換子像の現在の構造

非等方な3交換子CYでは、W=R∩Λ²V上の外積対の階数1/2/3を全て扱う。B⊂Gr(3,6)の上で、Q∈Sym²V⊗Wかつ(1+τ)(Q+Qᵒᵖ)=0という核は常に15次元である。rankQ=3の射影束開部は23次元で、R=W⊕imQの像閉包が認定済み23成分に等しい。トップ直線から[Q]を一意に復元できるので関係成分は有理である。全twistでは各通常同型類を実係数源の次元8以下で覆って上界23を得るが、全twist像が同じ一成分に入るとはまだ証明していない。

零交換子像W₀の入口は本文 `thm:moduli-nil-zero-image`。三変数対称三重形式F、a≠0、対称BのdetB=a²から十三次元源を取る。C=F(Z,−,−)と曲率係数dFを反転し、h=−a²/dFで巡回四次トップを定める。Fのapolar三二次式が基点なしという開条件により、E/(U)は二次完全交叉になる。Ann(Z)=UE=EU、Ann(U)=ZEという全次数零化対とTorスペクトル系列がEのKoszul性を与え、全係数AS十分性が閉じる。

Z,Uの直線を保ちWをPW+ℓZへ移す8次元群とトップ倍率が、G×Sの全ファイバーを与える。中心線kZ、Ann(Z)の線kU、ker Φ(U³,−)から旗を内在復元できる。旗8座標と、トップをa=1に正規化したFの10係数・Bの2係数によりW₀は有理20次元となる。一般有理同型商は5次元だが、その商の有理性は未証明である。

### W₀を含む一意な21次元成分

本文 thm:moduli-semisimple-zero-component が証明の正本。対称三重形式Fと可逆対称行列Hから曲率Kを作ると、K⁻¹は H⁻¹,F₀,F₁,F₂ の張る空間に入る。独立開部で K⁻¹=αH⁻¹+F_b と一意に書き、α≠0、λ²=−1/α、h=λ²bを課す。これは16係数開部の有限エタール二重被覆である。Schur補行列が恒等的に消えるため、巡回トップの縮約階数は4,6,4となる。反転奇部の固有直線と固有超平面から分解の6座標も復元できる。

AS性は有限Frobenius性だけでは結論しない。実二次双対E^quadに E3=4,E5=0 を課し、三元核の欠損公式でB3≥10を得る。B3≤10、三次交差線の左右縮約rank3、B4≤15の開条件を加え、Iyudu–Shkarinの三元分類と既存SR3有限十分性により非空開部全体でAS正則となる。曲線s=1でこれらの有限条件をQ(i)上で直接確認した。一般Koszul開性や四次元全atlasの網羅性は使わない。

Schur二重被覆はHesse直線上の非平方性により全体が既約であり、PH(−1,−1,i)へ至る多項式曲線の一般点もこの源に属する。アフィントップ像は16+6=22次元、AS点ではトップ直線が関係から一意に復元されるため、関係像Yは21次元。PH点で必要条件スキームX3の接空間次元も21なので同点は正則で、通る成分は一意である。W₀全体がYへ含まれ、その余次元は1。一般Aut1、有理同型商6、GL4商スタック5を得る。W₀を分離する閉条件は他の67成分との相違を保証し、19次元のZ_zbとも次元で分離される。

曲率恒等式はHesseの稠密二係数表示で三つのadjugate恒等式へ帰着する。独立検算ではH=Iの十変数について六つの5次minorが恒等零となることを確認した。変形の有限jetで障害が消える観察はこの証明に必要なく、探索出力は再現入力にしない。四列従属はH,K可逆の開部内では生じず、h=0を含む被覆全体もYに入る。D可逆源におけるrankK=1,2の全境界包含も、以下の独立な既約性・曲線・接空間の証明で解決している。

### 有理十九次元の零水平ブロック成分

証明は `thm:moduli-zero-bracket-component`。F∈Sym³W*、λ≠0、g∈W*を取り、f=F+λεとして、六関係を `{v,x_i}=0, ∂_i f+g_i v²=0` とする。B_fの次数3・4が10・15となる非空開部で、巡回syzygyが四元代数へ持ち上がる。LBSV Theorem2.6(5)・Corollary2.7からvの全次数の正則性とKoszul AS4性が従う。有限アポーラ階数をAS十分性に代用しない。

F_iii=2、F_012=1、その他0、λ=1、g=(1,2,3)では、QQ上でμ44、Θ41、軌道15、係数微分13、飽和微分19。滑らかな全域AS源に対する局所成分判定でZ_zbを認定する。真の中山−Iとc(R)=0により、他の19次元二成分Q1・冪零旗とも異なる。反転奇作用素の固有分解6座標と、λ=1にしたF10・g3の13座標が有理座標を与える。有理同型商の次元4と、その商多様体の有理性は区別する。

関係六列はλ≠0上で常に独立で、トップ平坦化は全14係数で R[[0,I],[I,0]]Rᵀとなる。したがって非AS点やF_i従属点も含めた全候補像がZ_zbへ入る。vの符号twistを戻すとLBSV Theorem3.1.6の線形項零・Q=I中央拡大となるため、代数族の構成自体は既知である。 BILN v1 Table7・Remark5.13のCentral Extensions TwistとHesse切片上で全係数の六関係が一致し、飽和像閉包がZ_zbに等しい。Table2・Theorem5.11の既知の変形計算・成分認定に対する独立再認定である。全Mの点ごとのHesse表示を主張せず、尖点三次を持つAS点との区別を本文 `prop:moduli-zero-bracket-biln` に記す。

### 中心平方零層と曲率作用素

`prop:moduli-curvature-independence` は、F_v=cH⁻¹ならv∧W⊂radKという一行の恒等式からrankK≤1を与える。従ってrankK≥2なら四列は独立である。逆はrankK=1では偽であり、F_iii=1、H=[[1,0,0],[0,2,1],[0,1,2]]が反例。K=0なら可換積x*y=Hf_xyが結合的となり、零化元または単位元から四列従属が従う。零化元型・非等方単位型・等方単位型の標準形と証明は本文に収録した。

六次元Sym²W上でC_F(H)=Kと見ると、tr C_F=0、C_F²=γ(F)I、γ=tr(C_F²)/6である。Hesse形ではγ=d⁴−c³d。Dolgachev公開稿§3.1.2のAronhold四次不変量Sに対しγ(F)=−S(F(x,x,x))と同定した。全十係数の恒等式と、体積形式変更に対する重み4を明記した。スカラー不変量は既知であり、演算子二乗恒等式の先行研究上の位置は未確認である。

双対中心zが平方零の全半単純c=0層は、C_F(H)=−λ²HとF_i独立で一意に表示できる。H≠0側は既約四重被覆γ(F)=λ⁴≠0上の階数3固有束で、H可逆部分が稠密だから全階数がYへ入る。H=0側はB_f[v;−I]であり、既知の17次元スカラーOre成分の係数−1切片かつZ_zbのg=0切片である。分解6座標・トップ倍率を入れた関係像閉包の次元はそれぞれ18と16で、共鳴条件γ=λ⁴を満たさないH=0のAS点が二像を分離する。この二つは指定部分層の成分であり、全AS閉包の追加成分ではない。

h=0をAS性だけで除外できない。F_012=1、H=K=I、λ=iの明示例は、三元量子核q=i上でσ=−I、δ(x_i)=−(x_jx_k+x_kx_j)とするKoszul Ore拡大である。全導分安定式と元の巡回トップとの一致を検証器が再生成する。

### D可逆Schur源の全階数

中心性・純W反転偶性を持ち、λ≠0・D可逆とする逆Schur源では、P=F_{Hg}、K=C_F(H)、d=gᵀHg、(λ²I−KP)H+K=0を課す。rankH=rankKが成り立つ。rank2の源は固定分解で既約15次元、rank1の源は既約13次元である。

rank2の既約性では、H=diag(1,1,0)に正規化した二変数三次形式の二スライスが独立な開部だけでなく、非等方cube・等方cube・零三次形式を全て扱う。退化時に自由になったgを保ったまま変形するため、特殊ファイバーを落としていない。rank1ではH=diag(1,0,0)、F_000=F_001=F_002=0、F_011F_022−F_012²=λ²が全条件で、残る四係数とgの三係数が自由である。

rank3→rank2とrank2→rank1の実際の代数的曲線を本文に与え、両端点でQQ上のΘrank39を得た。候補全体には四本の独立な三次syzygyがあるので全像⊂X3。Y上にある端点がX3正則であることと源の既約性から、rank1/2の全像がYへ入る。これにrank3とH=0を合わせ、D可逆の全像⊂Y∪Z_zbを得る。

### 半単純三対一層の全42係数

反転奇作用素が非零の半単純三対一型でc=0となる層では、固有直線の二次積での中心性と純W反転偶性は自動的に成り立つ。固定分解上の42係数テンプレートに平坦化階数六・対称入力階数六を課して全係数を覆い、D可逆の全層を逆Schur源へ移せる。従ってD可逆の全関係像はY∪Z_zbに含まれる（`prop:moduli-semisimple-full-coefficient-cover`）。有限Frobenius条件からAS正則性を結論するものではない。 全係数はd（1）、g（3）、P（6）、F（10）、λ（1）、水平対称二文字対合A（21）で、1+3+6+10+1+21=42となる。純水平四次部はΨ_ijkl=A_ij,kl+A_il,jk−A_ik,jlで一意に復元する。反転奇部の半単純固有分解とc=0による対称入力の全射から中心性を導くので、これを追加仮定にして被覆を狭めていない。巡回70係数上の線型条件の階数28と42列の全核は `code/verify_moduli_semisimple_coefficient_cover.py` で再現する。

反転奇巡回テンソル15次元とsl4の同型および逆写像係数3/4から、中心性の全対合を内在的に証明する別の表示を `lem:moduli-semisimple-intrinsic-recognition` に置く。`code/verify_moduli_semisimple_recognition.py` は15基底×256係数を検証し、42係数の全核を求める検証器と役割を分ける。

### 特異Gramブロックの認識

`prop:moduli-singular-schur-recognition` は、巡回apolar14641・中心一次線・半単純3対1分解・純W反転偶・λ非零・c(R)=0を仮定し、D特異と「あるu≠0でF_u=0かつg(u)=0」が同値であると示す。AS性・Koszul性は不要。E2の部分空間U2=⟨ze_i⟩、V2=⟨水平交換子/2⟩、Z2=⟨z²,Sym²W⟩について、c=0からE2=U2⊕Z2、反転偶性からZ2=V2⊥、従ってU2∩V2=ker⟨U2,Z2⟩となる。対合列がgとf_ijなので同値が従う。Dの階数をFの収縮階数だけで決めたという主張ではない。

D特異層ではFの本質変数は二以下で、gも不足方向を埋めない。中心平方零ではDは常に可逆なので、特異層は中心平方非零である。以下の中心商と縮約階数零・一・二の包含結果により、このD特異層の全有限実二次双対像、特に全AS関係像はYに含まれる。二平方族では共通欠落空間が2次元でもD階数3と4の両方が現れるので、D階数だけによる分類は不十分である。

### 三平方・二平方の全許容係数と像包含

`prop:moduli-three-square-boundary` は、三平方族の全許容係数 abcγ≠0（γ=1+ab+bc+ca）でのKoszul AS正則性を、(Z/2)³の色コサイクルと可換四二次完全交差により再確認する。既存族・その正則性の初出性は主張しない。全域でF=g=0かつD階数3であり、飽和像閉包T3は既約18次元、一般Aut次元1、有理同型商次元3、GL4商スタック次元2である。三係数の同型同定は有限なので、源3＋軌道15という次元計算が正当化される。

階数3試験点の六関係は巡回添字で

\[
 vx_i+x_iv+[x_j,x_k]=0,\qquad v^2-x_j^2-x_k^2=0.
\]

水平変数をi倍すると三平方族の(a,b,c)=(i,i,i)、γ=−2に一致するので、この点はKoszul AS正則である。実双対14641、μ44・Θ39・軌道15という有限検算とは独立の全次数証明である。実三元商には x²=y²=z²=0 に加えて [x,[y,z]] と [y,[z,x]] が現れるため、平方零三元二次核の指数増大から元代数の増大を推論してはならない。`prop:moduli-singular-rank-three-in-y` のエタールSchur曲線と固定minor−1/2により、この点はY内のX3正則21次元点でもある。この局所唯一性と既約性からT3全体がYに含まれる。

二平方横断族では係数(a,b,c,κ,u)に対し、η=1+(a+b)c、Γ=η+κab、Δ=u²η²+κΓc²と置く。全許容域abuΔ≠0でのAS正則性・Koszul性と全同型を既存の `thm:minus-two-square-transverse` から入力する。`prop:moduli-two-square-boundary` は、u=0を許す既約開部abΔ≠0の全点を三平方境界と合わせて扱い、飽和像閉包T2が既約19次元でT3⊊T2⊊Yとなることを示す。一般Aut次元1、有理同型商次元4、GL4商スタック次元3。係数同定に1次元の倍率が残るので、五係数をそのまま同型商の次元にしない。

二平方族の共通欠落空間ker(F,g)は全許容域で正確に2次元である。一方、D階数はη≠0で4、η=0で3となる。例えば(a,b,c,κ,u)=(1,1,−1/2,1,1)ではΔ=1/4、F_WWW=−4λ、g_W=4λだがD階数3である。従ってD階数3からF=g=0を結論できない。T3とT2は既認定成分Yの真部分像であり、全AS成分数へ重複加算しない。

再現は `code/verify_moduli_three_square_boundary.py` と `code/verify_moduli_two_square_boundary.py`。色コサイクル・双対関係・全係数トップとGram因数分解、二平方の係数行列式と階数分岐、明示同型・境界曲線を厳密計算する。全許容域のAS証明・全同型入力・像包含を有限標本検算と区別する。

### 階数5の非AS・非Koszul点とY包含

体はQQ、双対分解はL=kz⊕⟨e0,e1,e2⟩とする。λ=1、F_001=2（他0）、g=0、P=I、d=1、J=diag(1/2,1/2,0)、f_ij=(F_rij)_rに対して、対称二文字対合を

\[
 A_{ij,kl}=f_{ij}^{\mathsf t}Jf_{kl}+\delta_{ij}\delta_{kl}
\]

とし、純W四次部分をΨ_ijkl=A_ij,kl+A_il,jk−A_ik,jlで定める。中心文字を含む係数は(d,g,P,F+λε)で指定する。K=diag(−1,−1,1)、D=[[I,I],[I,K]]は階数5である。実二次双対E=T(L)/(R⊥)を計算するとE3=4,E4=1,E5=0、四次トップはΨに比例するので、有限アポーラ商の切断ではなく実14641対称Frobenius代数である。μ44・Θ39・軌道15も確認されている。

元代数の中心二次元Z=v²+x²+y²−z²で割ると、三元核

\[
 B=k\langle x,y,z\rangle/(z^2,\ xy+yx+yz-zy,\ x^2-xz+zx)
\]

上の実Ore商A/(Z)=B[v;σ,δ]/(v²−Θ)=B⊕Bvを得る。a=x+z、b=z−xによりB=k⟨a,b,y⟩/(ab,a²+ba+b²,ya−by)である。六簡約の全17重なりを閉じるとy³とby²の任意の連結語が相異なる正規語となり、自由二生成部分代数と指数増大を得る。従ってAは非ASであり、Aと実双対Eはともに非Koszulである（`prop:moduli-singular-rank-five-nonkoszul`）。B3=10・B4=17だけによる判定ではなく、ZのA上の正則性も仮定しない。左右縮約階数1のため全縮約三元有限判定が適用できないという障害は引き続き有用である。

同じ点へのSchur曲線はF001=2、F002=F112=F222=t、H=diag(1/2,1/2,t⁻²)、λ²=(t²−2)²/(4−t²)、λ(0)=1である。全256トップ係数の極が相殺し、元候補へ正則に特殊化する。四列小行列式4t(t²−2)と端点の主六次minor4により関係点も延長するため、この非AS点はYに属する。Θrank39とdimY=21からX3正則21、局所唯一成分Yを得る。成分閉包への包含・必要条件スキームの正則性・実二次Frobenius条件は、候補自身のAS性やKoszul性を保証しない。

再現は `code/verify_moduli_rank_five_boundary.py` と `code/verify_moduli_singular_schur_candidate.py`。前者は六関係空間の一致、追加簡約のイデアル所属、全17重なり、自由部分代数の全次数語条件、導分安定性・二乗恒等式、退化の全係数と固定minorを扱う。後者は実双対と接空間の既存計算を担当する。新規性・優先権は未確認である。この半単純(1,3)・c=0層の全AS像包含はMOD-047〜049で確定しており、成分閉包の全境界点のAS性とは区別する。

### 階数三具体点の独立Koszul証明

三平方族への同定とは別に、実二次双対Eに0、4直線、4平面、2超平面、E_+の12右イデアルを明示する。全コロンをQQ(i)上で検証し、ホモロジー次数と生成部分の次元によるTorの二重帰納からKoszul性を得る。有限Hilbert一致を全次数へ外挿しない。証明は `prop:moduli-singular-rank-three-as`、検算は `code/verify_moduli_rank3_koszul.py`。

階数5点には指数増大の証明に加え、全1024語と1536関係列の整数行列のrank965、逐次商の次元(1,4,10,20,35,59)、独立59汎関数による有限証明書がある。`code/verify_moduli_rank_five_hilbert.py --full-certificate` が再生成する。その実双対は通常の対称Frobeniusであり、BILN v1 Question2.12への別の肯定例となる。既存独立稿のgraded symmetric例とは一次中山I/−Iにより次数付き非同型である（`cor:moduli-symmetric-nonkoszul`）。初出性は主張しない。

### 縮約行列の階数零：全AS像の閉包はT3

命題 prop:moduli-singular-rank-zero-in-y はF=g=0の全層を扱う。Pは可逆で、不変量 d_*=λ²Ψ(z⁴)/detP を用いP=I,λ=1へ正規化する。d_*≠−1の全apolar候補像はT3に入る。d_*=-1では四元数係数X²の全4成分が関係平面に入り、X^nの単位係数が全nで非零のKoszul交差を与えるため、実二次双対は有限でない。従ってF=g=0の全AS点はT3に含まれる。逆に三平方族の全許容点はAS正則かつF=g=0なので、全AS関係像の閉包はT3に一致し、既約18次元である。

包含では非退化3空間Z2の対合を使う。d≠0,-1では水平対合A=d^(-1)I⊗I+Q⊗Q+R⊗Rから adjQ+adjR=cI, c≠0へ帰着し、エタール変形で同時対角化する。d=0ではWitt基底から Q=adjR−(1+tr(adjR))I/2 を得る。いずれも元点で水平二文字だけがZ2を張るとは仮定せず、z²を加えた全射を保つ。対角源 G_ii=a_i,G_ij=−1、detG≠0、d=1^tG^(-1)1 は既約3次元である。b_i=a_i+1=t_i²≠0の非空稠密開ではX_i=i t_i x_iの変換が三平方係数α_i=i t_i/(t_j t_k)を与え、γ=detG/(b0b1b2)≠0、六関係の変換行列式−i t0t1t2≠0を満たす。この開部と対角源の正則な関係写像から全対角像がT3に入り、元の全候補の変形へ戻して包含を得る。各AS点が通常の三平方表示を持つことやT3の全境界点のAS性は主張しない。

検証器 code/verify_moduli_singular_geometry_rank_zero.py は全係数曲率恒等式、Vandermonde式、対角源の全256係数と階数6因子分解、基準点のQQ接空間、三平方への全六関係変換とγ恒等式を再生成する。全候補のAS性や層の独立成分性は主張しない。

### 特異層の中心商と水平二関係

`prop:moduli-singular-central-reduction` は、全D特異層でp=z²∉U2+V2を示す。共通欠落空間S=ker(Cᵗ)上のP:S→W*が単射であることが要点で、中心zの乗法階数は1,4,4,1となる。従ってE/(z)のHilbert列は(1,3,2)、次数二の交換子像は正確にrankCである。Ann_E(z)≅(E/(z))*（次数を4だけ移動）もFrobenius対合から従う。

元の関係空間には水平二関係q1,q2があり、残る四関係をvx_i+x_iv=δ_i、v²=θと書ける。水平鉛筆の交代射影階数はrankCである。この二次表示から水平代数の埋込み・全次数Ore自由性は推定しない。rankC=2なら(U2,V2,z²)の七入力がE2を張り、非零六次主Gram小行列式が全層を覆う（`cor:moduli-rank-two-seven-input-cover`）。

### 縮約階数一：全有限双対像はT2

`cor:moduli-rank-one-full-in-t2` はrankC=1の実二次双対有限な全候補をT2へ含める。二平方横断族の稠密AS部分がこの階数を持つため、rankC=1のAS関係像の閉包は正確に既約19次元のT2である。全候補のAS十分性や、各点が二平方横断の通常表示を持つことは主張しない。

可逆K域の証明は `prop:moduli-rank-one-nondegenerate-in-t2`。F=fℓ³、g=hℓとし、非退化Z2の対合からp=z²とbを取る。p,b平面が非退化なら、残る形式Rの随伴行列はaJ⁻¹+b0 uuᵗとなる。Rの階数3は二元対称関係鉛筆、階数1以下は平方関係を与え、有限双対から排除される。階数2の固定ℓ源は既約12次元、分解6・方向2・トップ倍率−1を加えた像次元は19以下で、一般T2を含む。p,b平面のGram行列式Δ=0も、平方障害とWitt対合の変形で非退化域へ移す。非対角二元ブロックの対角化可能性は仮定しない。

特異K域の証明は `prop:moduli-rank-one-degenerate-in-t2`。rankK=2、rankD=4で、S=ker(Cᵗ)上のPとQ2=Z2∩U2⊥は非退化である。P=diag(I2,ρ)、K=diag(λ²I2,0)に正規化し、全水平対合をQ2から復元する。d≠0では平方鉛筆障害によりρ=−dλ²が強制され、(ρ_t+dλ²)(λ²−tρ_t)+t h(f+λ²h)=0を解いてK_t=diag(λ²I2,t)へ変形する。d=0では平方障害を除いたWitt表示をd_t=tへ変形し、前の場合へ移す。有限双対は、ある次数Nの関係倍行列の全射性という開条件で保つ。AS性の開性を入力しない。

### 縮約階数二：全有限双対像はY

`cor:moduli-rank-two-full-in-y` はrankC=2の実二次双対有限な全候補をYへ含める。共通欠落線S=ksについてP(s,s)≠0やdetK≠0を仮定せず、D階数五と四をともに扱う。

D階数五の証明は `prop:moduli-missing-line-nondegenerate-smoothing`。五次元U2+V2と直交補線によるGram表示A=fᵗHf+Q⊗Q、P=F_Hg+hQ、d=gᵗHg+h²を使う。二変数曲率κ=0なら二次元可換単位代数の指標が平方関係を与え、実双対の全次数が非零になる。κ≠0でH可逆なら、F_tの欠落方向縮約をtQ、H_t=diag(H,t⁻²)として全係数をSchur源へ移す。H階数1はQ0=(hκ/J)(adjH−det(H)F_Hg)、J=det(I−HF_Hg)≠0による変形で含める。P(s,s)=0では−hdetQ=λ²、detK=−(detQ)²≠0からHの可逆性が強制され、同じ平滑化が成立する。

### D階数四の共通正規形と全係数変形

rankC=2では、欠落線をke2に選ぶと六入力(ze0,ze1,V0,V1,V2,p=z²)が全域で基底となる。可逆Gram行列Gとb_ij=(F0ij,F1ij,0,0,0,Pij)ᵗによりA_ij,kl=b_ijᵗG⁻¹b_klを復元でき、rankD4は(G⁻¹)66=0と同値である。証明は本文(CR5)–(CR6)。

`lem:moduli-rank-four-normal-form` はQ2の生成元qをβ(q,p)=1に規格化し、q=zw+v0、g(w)=1を用いてw=e0、g=e0*とする。二元縮約M=F0、N=F1とあるhによりA=M⊙P−dM²+hN²となる。ここでM⊙P=M⊗P+P⊗M、M²=M⊗Mと書く。r=(P02,P12)ᵗ、p0=P22なら、Kの左上ブロックは−p0 adjM、交差列はadjM r、最後の成分はk=−tr(adjM P0)+d detM−h detNであり、λ²=rᵗadjM r+p0k、detK=p0 detM λ²が成り立つ。

`prop:moduli-missing-line-rank-four-binary-square` によりMが特異なら平方関係がある。M=0ではv²、rankM=1ではw∈imKからM=diag(0,c)、h=0が強制され、v²+cx1²とvx1+x1vが関係に入る。従ってこの全枝は実二次双対の有限性と両立しない。

M可逆・P(s,s)≠0ではKも可逆であり、`prop:moduli-missing-line-rank-four-invertible-k` の全係数変形でD階数五へ移す。λの平方根はエタール局所的に選ぶ。全Gram復元と曲率を同時に保ち、既認定のD階数五の像包含とYの閉性を用いる。M可逆・P(s,s)=0ではKは階数2、h=0となる。内在的正規化からP02≠0が自動で、e2方向の基底変更によりP00=P01=0とできる。Mの係数をα,β,γ、δ=detM、δ1=detNと書くと、η_u=α−dδu+δ1u²、P22,u=λ²u/η_uという有理変形が非等方・可逆K域へ移す。これは元のP02≠0、P12≠0の両chartを覆い、全二対二階数六・対称入力全射性・rankC2・rankD4を保つ。証明は `prop:moduli-missing-line-isotropic-rank-four-smoothing`。

### 半単純三対一・c=0層のAS像閉包

`thm:moduli-semisimple-layer-exhaustion` により、反転奇作用素Nが非零半単純で固有値重複度(1,3)、c(R)=0となる全AS関係像の被約閉包はY∪Z_zbに一致する。実二次双対が有限な全候補も同じ和集合に入る。D可逆の全像を逆Schur源で覆い、D特異ではrankC=0,1,2をそれぞれT3、T2、Yへ含める。逆の包含はYとZ_zbの構成に用いた同層の稠密AS源から従う。従ってこの限定層の閉包は既約成分二つ、次元21と19に尽くされる。この限定層は認定した全体成分へ含まれる。

全次数障害・源の幾何・像包含は本文の証明による。中心商、可逆Kの階数一、D階数五の検算は `verify_moduli_singular_central_reduction.py`、`verify_moduli_rank_one_nondegenerate.py`、`verify_moduli_missing_line_smoothing.py` にある。縮約階数一の特異K域、共通二元平方障害、非等方・等方のD階数四の検算は `verify_moduli_rank_one_degenerate.py`、`verify_moduli_rank_four_binary_square.py`、`verify_moduli_rank_four_invertible_k.py`、`verify_moduli_rank_four_isotropic.py` が分担する。追加四検証器のPASSと独立AIによる証明点検を確認した。人間の確認・形式証明・外部査読は未実施であり、組版・PDF表示・保存の実施状態はVALIDATIONを正本とする。

## 係数正規化による上界

有限型係数族 S とその相対Aut Pの既約成分Eについて、S′=closure(image(E→S))と置く。一般Aut次元をaとすればdimE=dimS′+a。写像 `(g,s,H)↦(g⊗g)(I⊗H⁻¹)R_s` のファイバーは、共役とHのスカラー倍による自由な `Aut(C_s)^0×Gm` 作用を持つ。よって像閉包の次元は **15+dimS′以下**。特殊係数に支えられた垂直成分も含む。

発散零二次導分は九係数族と六係数族で全域を覆える。det(v,q(v),Dq_v q(v))が非零ならそれを基底に取り、恒等的に零なら射影平面の直線葉が一点を通ることから六係数表示へ移る。全通常twist像は≤24。

中心拡大は生成元の平行移動で対称Lの対角を消し、中心元の倍率で六つの七係数切片と二係数零枝へ移る。Hesse型の全通常twist像は≤22。さらにCY中央終端の一般三次式を、滑らかなHesse一係数族と特異八標準形へ分類し、勾配方向の消去と重み(1,2)の倍率切片を用いると全係数域を≤8へ落とせる。全通常twist像は≤23。この全CY中央正規化は本文に証明があるが、JSON atlasへの全切片の実装はまだない。

原始八乗根a⁴=−1の(3,1)層は、g=0で3D ASの全26通常同型表から源次元≤3、g≠0で一面・五曲線・七点から源次元≤2となる。三次トップとθは有限minorパッチで取り、源次元を増やさない。g=0の量子部分と対角twistは、指数行列det−16のトーラス同種写像により量子四空間の全六比を覆う。従って全twist次元は正確18、g≠0部分は≤17。(2,2)層はF(a,d)、G(a,ε,t)、量子超平面比A(a,λ)の実曲線と有限点で全域を覆い、全twist≤16。出典の全係数正則性と被覆を入力にし、原始八乗根四参照の機械抽出は未完のまま区別する。

非等方CY三交換子では17種類の有限正規化源の次元は最大8で、全twist次元は正確23。CY c≥5は三点から≤15、c=4は二係数以下から≤17、c=3の等方α/βは中央/Oreの≤23/24、非等方は23となる。従ってCY c≥3の全twist像は23以上24以下である。一次低下型の源ではΔ≠0だけにせず dim E3=4, dim E4=1, E5=0 を全て保持する。これらは指定終端群の上界であり、CY c≤2や全AS4モジュライの最大次元を決定したものではない。

## 半単純二対二の通常像・全自己同型・残るtwist像

原典は `proofs/SCALAR_MINUS_ONE_ODD_RANK_FOUR_SEMISIMPLE.tex` の `subsec:scalar-minus-one-odd-rank-four-semisimple` である。t≠0の第一表、t=0の第二表、全係数Koszulフィルトレーション、全同型・Autを入力とする。ここでのt,λ,Cは原典内の局所記号であり、半単純(1,3)層の記号と区別する。

### 通常表示の全域と三つの成分

第一表はs=u/t、r=v/tにより、αγ=1+λ²、λC(1−sr)≠0を満たす滑らか既約5次元源となる。六語xy,yx,xq,qx,xp,yqの小行列式−2λは全域で非零であり、α=0、γ=0、両方が零の場合も関係射を定める。一般点(s,r,λ,α,C)=(2,3,5,2,7)の固定有理小行列式からμrank44、Θrank42、軌道15、パラメータ微分5、飽和微分18を得る。全域AS性と滑らかな源を合わせて18次元成分Z22を認定する。一般Aut1・有理同型商3・GL4商スタック2であり、成分や商の有理性はこの次元だけから主張しない。

第二表の全点は、D(t)=At−u²、I(t)=[Av²+t(1+t²−2uv)]/D(t)、α=A−u²/t、γ=I(t)−v²/t、λ=t−uv/tで第一表へ動く。六語xy,yx,xq,qx,xp,pxを単位行に直すと、全係数がD(0)=−u²≠0を分母とする正則関係族となり、端点が元の第二表に一致する。従ってα/γ零境界とt=0を含む通常両表の全飽和像閉包はZ22である。証明は `prop:moduli-semisimple-two-two-source-closure`。

例外点s=r=α=γ=0、λ=±iではH=diag(1,z,ε,εz)、ε²=1、z≠0の連結な追加自己同型が現れる。4枝のtwistは、列変換と生成元の対角変換・置換により一つの六関係族B_i(z,1)へ一致する。その全域AS性は原典と通常twistから従い、真の中山はν=diag(−z⁻²,−z²,−z⁻²,−z²)、detν=1である。z=2のQQ(i)上の固定minorはμ44・Θ45・軌道14・飽和微分15を与え、閉包Z_tor,22は15次元成分となる。全域でdiag(a,b,a,b)がAutであり、一般Aut2・有理同型商1・GL4商スタック−1となる。既存の同次元成分とは、Q/Vのdetν=−1、Clifford–Oreのdetν=±i、剛性成分の一般Aut1により分離する。証明は `thm:moduli-sem22-torus-component`。

第二表A=0上のb=(xp)(yq)の両符号枝は、源のAutによる共役で同じ像となる。正規化トーラスによりu=C=1、a=uvとし、全twistを一係数の六関係

$$
xy-iyx,\quad pq-iqp,\quad x^2-aq^2,\quad p^2-ay^2,\quad [x,q]+iy^2,\quad [y,p]-iq^2
$$

へ移す。原典の全域AS性と通常twistから全a≠0でKoszul AS正則であり、真の中山はIである。a=6でのQQ(i)上の固定minorはμ44・Θ44・軌道15・パラメータ微分1・飽和微分16を与える。滑らかなGm源による像閉包Z22,CYは16次元成分で、一般Aut1・有理同型商1・GL4商スタック0となる。既存16次元の量子twist三成分とは一般Aut次元、Q4/Q5六成分とJη四成分とは真の中山によって分離する。証明は `thm:moduli-semisimple-two-two-boundary-component`。

### 全相対Autと次元上界

四座標点と反転奇作用素の二固有面から、モノミアル置換は分割{xy}|{pq}を保存または交換する8個へ絞られる。第一源の被約相対Autは共通スカラーを含め、一般対角2成分（各6次元）、零混合係数上の追加有限対角2成分（各4次元）、例外連結トーラス4成分（各3次元）、a=(xy)(pq)の2成分（各5次元）の計10成分である。第二源では恒等とc=(xq)(yp)が各2成分・各5次元、A=0上のa,b=(xp)(yq)が各2成分・各4次元で、計8成分である。特殊係数上の枝を全て含む分類は `prop:moduli-sem22-full-relative-aut` にある。

両源を保つ3次元トーラスD=diag(a,b,c,d)、ab=cdと、Hの非零倍率を同時に作用させると、GL4×相対Autからtwist関係像への各ファイバーは自由な4次元軌道を含む。従って相対Aut成分Pの像次元は16+dimP−4以下である。第一源の上記4種類は順に18、16、15、17以下、第二源は恒等/cが17以下、a/bが16以下となる。一般対角2枝はいずれもZ22へ一致するので、全twist像次元は正確18で、18次元の像成分はZ22だけである。この結論から全twist像閉包がZ22だけ、またはZ22とZ_tor,22だけで尽くされるとは結論しない。

### 解決済みの包含と追加成分の存在

共通sign diag(1,−1,−1,1)のtwistは、第一表で(λ,α,γ,C)→(−λ,−α,−γ,−C)、第二表で(u,v,A,C)→(−u,−v,−A,−C)となる。s=r=0上の追加有限sign diag(1,−1,1,−1)も、生成元変換diag(−1,1,1,1)で元の通常表示へ戻る。従ってこれらの全像はZ22へ入る。

第二表のc=(xq)(yp)枝は全uvC≠0・全Aで既存の23次元成分Z_secへ入る。twistを四対称関係・二交代関係へ明示し、Klein判別式非零域で巡回割線正規形の混合積rank3と核の二次行列式非零を確認する。既約な係数源上で関係射が正則なので、閉性により判別式零も含める。証明は `prop:moduli-semisimple-two-two-boundary-swap`。通常表示の境界変形から自動的にtwist包含を推測したものではない。

第一表a=(xy)(pq)の各符号枝は同じ17次元既約像閉包W_aを与える。全表示点で交代関係は零、純対称関係は2次元で、非零の階数2以下の対称関係を持つ。(AX6)の正則点を通る成分の一意性が、他のあらゆる成分への包含を排除する。包含先は以下の19次元Z_axに一意に決まり、W_a自身は成分ではない。非包含の証明は `prop:moduli-sem22-residual-image`、`cor:moduli-sem22-additional-component-exists`。

既存成分との分離は、交代・対称関係の閉条件、Y/Z_zbで成立する3(tr N³)²−(tr N²)³=0、真の中山の特性多項式、Aut次元の上半連続性、同じ17次元のSklyaninとS∞に対する対称関係の条件を使う。F2を「R∩Sym²Vに非零の階数2以下の二次形式を持つ関係平面R」の集合とすれば、射影的なincidenceからF2はGrassmannian全体で閉であり、W_aはF2に含まれる。S∞の標準点では純対称関係の鉛筆diag(−s,s+t,s+5t/26,s−99t/26)の四つの特異比が相異なり、階数2以下の非零元を持たない。同じ17次元の既約閉集合なのでW_aはS∞成分へ含まれない。これは通常源のパラメータ数や接空間19だけから追加成分を推測したものではない。

二組の中心因子軸が一致する源S_axを、A₀=P²−m²、B₀=Q²−n²として (t²−1)A₀B₀=4PQ、A₀B₀u(t+1)≠0で定める。これは滑らか既約5次元で、全域AS性は `research/proofs/SCALAR_MINUS_ZERO_FOUR_MATCHING_AXES.tex` の10個の左イデアルによる全次数Koszul filtrationを入力する。原典の巡回Gramから六列を取ると固定minorは−2uA₀B₀。そのGL4飽和像閉包がZ_axである。

W_a(3,1,2,7)を(a,b,c,d)=(x,y,q,p)と置換すると、(P,Q,m,n,u,t)=(21/16,3/112,63/16,9/112,−2,5/3)の点へ移る。全256トップ係数および六関係空間が一致する。有理五座標α=m/P、β=n/Q、P、t、uでの厳密階数はμ44、Θ41、O15、P_par5、(O|P_par)19である。よって源の微分と接空間次元が19で一致し、Z_axはX3およびAS閉包の成分、同点はX3の正則点となる。同点を通る成分が一つなので、既約W_a全体の包含先もZ_axに一意に決まる。

全Q=1切片ではλ=(ξ−ξ⁻¹)/2、w=(ξ+ξ⁻¹)/2とし、P=−2Cλ/(1−r²)、Q=−2λ/[C(1−r²)]、m=rP、n=rQ、u=−2、t=w/λで全六関係を同定できる。源の有理性から同型商の有理性は推論しない。新規の再現資産は `code/verify_moduli_matching_axes_component.py` と `research/moduli/matching_axes_component_certificate.json`。検証器は固定証明書を読み取るだけで、全域AS性と幾何の証明は本文を参照する。

同じc=0・半単純(2,2)層でU²=W²=Z(E)₂、dim Z(E)₂=2となる通常像は、以下の全層閉包で処理した。

原稿の証明、独立AIによる局所点検、固定有理数/QQ(i)計算、全係数恒等式を区別する。再現資産は `code/verify_moduli_semisimple_two_two_component.py`、`code/verify_moduli_sem22_relative_aut.py`、`code/verify_moduli_semisimple_two_two_boundary.py`、`code/verify_moduli_semisimple_two_two_torus.py`、`code/verify_moduli_semisimple_two_two_boundary_swap.py`、`code/verify_moduli_semisimple_two_two_boundary_component.py` と対応する固定小行列式証明書である。実行・組版・PDF確認・保存の現行状態は [VALIDATION](VALIDATION.md) に記す。三つの認定成分Z22・Z_tor,22・Z22,CYの他成分との相違と、外部文献に対する新規性の確認は別であり、文献全照合、人間の確認・形式証明・外部査読は未実施である。

### 横断源・重根二曲線と二次積二次元の全層

横断源は a b κ(t₁²−1)(t₂²−1)(t₁²−t₂²)≠0 の五次元開集合である。d=1/[a(t₁²−1)]、c=1/[b(t₂²−1)] とし、中心対合の純四次を κab、−κcd、(ad−bc)/(κbd)、−(ad−bc)/(κac) とする。混合行列は C=diag(a,b,c,d)、K=diag(t₁a,t₂b,t₂c,t₁d)+J である。巡回Gramは全域階数6、一次縮約4独立なので、AS性を仮定せず全候補がX3に入る。

(a,b,κ,t₁,t₂)=(5/8,13/25,−99/65,3/5,12/13) は既存 S∞(4,−25,−7/33) の点と全256係数で一致する。同点はX3正則17次元、五係数源の飽和微分も17である。源の既約性から全候補像はZ∞へ含まれ、その閉包はZ∞に等しい。既知AS源の飽和像が稠密可構成で非空開を含むので、横断源のAS部分も稠密である。全候補のAS十分性や一般のAS開性を仮定しない。

原典の重根二曲線(ts),(tt)には、二元積の全係数変形と混合ブロックの平方根を明示した。ρ∉{0,±1}、λ²=ρ²−1を固定し、S⁴−4(ρ²+s²)S²+16s²=0 の(s,S)=(0,2ρ)を通る枝を取る。S方向微分16ρ³が非零なので端点で正則であり、混合Schur式を保って一般点の四因子軸が相異なるように変形できる。従って両曲線の全許容係数はZ∞に入る。両重根の一致軸の全排除を合わせ、**U²=W²=Z(E)₂・中心二次元の全AS通常像閉包はZ_ax∪Z∞、次元19と17**となる。

証明は `prop:moduli-transverse-axes-infinity`、`prop:moduli-tangent-binary-infinity`。再現先は `code/verify_moduli_transverse_infinity.py`、`research/moduli/transverse_infinity_certificate.json`、`code/verify_moduli_tangent_binary_smoothing.py`。原典は `SCALAR_MINUS_ZERO_FOUR_TRANSVERSE_SECANT.tex`、`SCALAR_MINUS_ZERO_FOUR_TANGENT_BINARY.tex`、`SCALAR_MINUS_ZERO_FOUR_DOUBLE_AXES.tex`（全て `research/proofs/`）。一方の二次積が一次元の場合は、次の中心二元核の全域包含を用いる。全自己同型twist像の分解と全AS4成分の網羅も別に残る。

### 中心二元核の二型と半単純二対二全層

第一型の源 m²−λ²=1、λ≠0、F=diag(f₊,f₋) は滑らか既約3次元で、原典の全域Koszul AS入力を持つ。稠密開 m f₊f₋≠0 では a²=b²=sq、ab=p、c²=f₊p、cd=q、d²=f₋p と中心積を変形する。δ=f₊f₋とし、S⁴−4(m²+s²δ)S²+16s²δ=0 の(s,S)=(0,2m)を通るエタール枝から混合行列の平方根を取る。固定6minorは−(1−s²δ)²であり、端点を含め関係射は正則。一般点の四軸が相異なるので横断源に入り、全像⊂Z∞となる。源の既約性と閉性からm=0・F=0も含む。像閉包15、一般Aut2、有理同型商1で、Z∞の余次元2部分である。

第二型ではr²−λ²=1、rλ≠0、F=diag(f,g)とし、原典のLをrQ⊗Qに取る。ξ=r+λにより滑らか既約3次元源となる。その飽和像閉包Z_cbは新たに認定した17次元成分である。(ξ,f,g)=(2,2,3)でQQ階数はμ44・Θ42・O15・P3・OP17、接次元は18。余剰接方向D=(25(a²−b²),−75ba,89ca−15db,15cb+80da,9cb,0)に対し、全60座標で一次部が零の単一Schur成分は−4500t²+O(t³)となる。42個の独立な一次式を形式消去しても非零二次項が残るので局所次元≤17、飽和微分の下界と一致して成分性が従う。巡回四次形式の接次元が全係数で18以上であることと合わせると、完備局所環は滑らかな17次元芽の二重構造であり、この点を通る成分はZ_cbだけである。

原典の第二型全源 ℓ₊₊ℓ₋₋=ℓ₊₋ℓ₋₊=1+λ²、λ≠0、L≠0 は、k[λ]上のmonic Gröbner基底による自由性と一般トーラスへの単射から既約である。λ²+1≠0の稠密開は二平面の対角等距離で全ℓ=rに正規化でき、関係射の正則性と閉性からλ²+1=0の全許容非零LもZ_cbに入る。これに局所成分の一意性は使わない。

既認定18次元以上は認定点の局所次元17から除かれ、16次元以下は次元で除かれる。17次元の五成分は、二つのOreのAut≥2、Nの真の中山、通常Sklyaninの一般純対称関係0、S∞が閉incidence F2へ含まれないことにより分離する。二つのSklyaninとの比較では同次元の閉包が等しくないことを使い、認定点の非所属まで主張しない。一般Aut1、有理同型商2、GL4商スタック1である。

原典DOUBLE_AXESの全被覆では一方の二次積が一次元なら他方の二元形式Q_Wは平方障害により非退化であり、中心二元核の二型で尽くされる。両二次積二次元の場合と合わせ、**全c=0・非零半単純(2,2)通常AS像の被約閉包はZ_ax(19)∪Z∞(17)∪Z_cb(17)**となる。三成分の稠密AS源が逆包含を与える。全自己同型twist像の全分解、全AS4の網羅は別問題である。

証明全文は独立稿 `prop:moduli-quadratic-obstruction-bound`、`thm:moduli-central-binary-second-component`、`prop:moduli-central-binary-first-infinity`、`cor:moduli-sem22-zero-full-layer`。再現資産は `code/verify_moduli_central_binary_component.py`、`research/moduli/central_binary_component_certificate.json`、`code/verify_moduli_central_binary_first_smoothing.py`。原典の全域AS性と有限計算による成分認定を区別する。

## 有限atlasと次の一手

[terminal_atlas.json](moduli/terminal_atlas.json)は、係数域、許容条件、六関係、正則性入力、相対Autの方程式、右twist写像を持つ。引用元47ファイルをGit blob SHAで固定し、原索引の38行と照合する。現行は全表示抽出28・部分10・未抽出0、91チャート・215検算点、未抽出枝群7。正負三重のFH・CH・CN・QHの全係数表示を含むが、転記済みは全相対Autや成分包含の処理済みを意味しない。

| 終端の位数 | 参照数 | 全係数表示を抽出 | 部分抽出 | 未抽出 |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 1 | 0 |
| 2 | 4 | 2 | 2 | 0 |
| 4 | 14 | 11 | 3 | 0 |
| 8 | 11 | 11 | 0 | 0 |
| 16 | 8 | 4 | 4 | 0 |

上の38参照は有限終端被覆の索引である。各係数射の相対自己同型には特殊係数で増える枝があり、終端表示を全抽出した参照でも全 twist 像の既約分解は別に必要である。


可逆行列Hについて相対Autは `D(H⊗H)R=0` とdetHの逆元条件で表す。ピボット有限開を明記し、一般点だけの基底を全係数へ流用しない。FH2では二つのSchur補条件を全記号係数で元の四次トップ条件と照合し、共鳴値を含む四チャートを保持する。

1. 有限射影群の49候補のうち残るスペクトルで通常像の極大性を判定する。正次元側では0011・0012・0112・0123・0124と単冪型(4)の全四行を処理した。0001も全30成分で尽きる。単冪(3,1)も全係数を被覆した。残る二分割は一般階数2の三表・1の三表でAS点と含有成分を調べる。


旧来の十三イデアルのcolonの概念化、局所監査、公表整理は、この最優先課題に必要な場合の副課題として保持する。

三交差余補の全係数の被覆は三支持定理に統合した。

## 方法の注意点と再現

`X3` は必要条件スキームであり、接空間の小ささだけからAS正則性を結論しない。各認定には独立な全域正則性入力と滑らかな源を使う。接次元が像より一大きい場合には、全一次部が零の定義方程式の二次項を接空間へ制限し、非零なら形式消去により局所上界を一つ下げられる。これは接空間だけの議論ではない。特異な源から接写像が全射であるだけでは不十分であり、BILN v1 Proposition5.1の一般形をそのまま適用しない。個別の正則な族の結論を一括して否定するものでもない。

共通 `code/moduli_tangent.py` はRREFから商を作り、PBWを仮定しない。新しい `code/verify_moduli_scalar_minus_components.mjs` は固定小行列を反転した商・核を使い、65537上の非零minorを標数零へ持ち上げる。有限体のRREFピボットを標数零のものと同一視せず、μの標数零階数44は独立なAS十分性から使う。有理数を既定とし、指定した代数体でも厳密なRREF・零判定・小行列式を扱う。浮動小数点入力を拒否する。有限終端は全許容根で接空間を確認し、四次トップから真の中山を復元する。有限点の検算は全係数の十分性や被覆の証明ではなく、それらは本文の構成・正規化・全同型の証明による。

九成分・W₀・PH奇数8軌道の18固定minor、CY巡回核三型、PHのQ(i)上のΘrank39と21列の核は node code/verify_moduli_scalar_minus_components.mjs、境界・同定70式は node code/verify_moduli_hyperplane_degenerations.mjs で再現する（Node.js 18以降、外部パッケージ不要）。両CLIを実行しPASSした。新しい python3 code/verify_moduli_ternary_curvature.py、python3 code/verify_moduli_nil_zero_curve.py、python3 code/verify_moduli_nil_zero_core.py はPython 3・SymPyを使い、外部入力なしで恒等式・曲線・有限AS条件を再生成する。新しい六検証器は零水平成分の接空間・全係数幾何、四列独立性、中心平方零、階数二・一境界を分担し、いずれもPython 3・SymPyのみで動く。組版・PDF表示と保存の状態はVALIDATIONに記す。

再現コマンドの正本は `STATE.moduli.validation_commands` と [VALIDATION](VALIDATION.md)。主要な新検算は `python3 code/verify_moduli_finite.py`、`python3 code/verify_moduli_quantum_twists.py`、`python3 code/verify_moduli_hyperplanes.py`、`python3 code/verify_moduli_scalar_sklyanin_ore.py`。atlasは `python3 code/verify_moduli_atlas.py` で実行でき、完全なrepoでは `--source-root .` により引用元hashとCSVも照合できる。ソースがない環境ではその照合を実施したとは報告しない。全検算は既存固定証明書を上書きせず、巨大な外部資産を要しない。

文献の確認版・定理・仮定・未確認点は [CURRENT_COMPARISONS](literature/CURRENT_COMPARISONS.md) に集約する。量子互換Tは既知のOre Type S₂、巡回Oreは既知のType A₂、スカラーOreは既知のType A₁であり、全係数の六関係一致を示す。Type HはFBの一つと明示同定した。Z22・Z_tor,22・Z22,CYを含む全認定成分と既知族との厳密な同定、有限終端・二重互換・三重固有値層の未確認の文献比較、および独立した新規性・優先権の確認は未完である。原稿は未投稿である。
