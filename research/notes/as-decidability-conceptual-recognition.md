# as-decidabilityからの概念的認識の入力

2026-12-12 / 外部入力版3。

本ノートは、as4の全分類を用いずに正則性を認識するための一般原理と、指定された可換完全交叉への全持上げについての結果を参照する。一般定理とその証明の正本はas-decidability、as4の具体的な族への適用・分類・同型判定の正本は本repoとする。既存の全分類・全成分・公表工程を変更するものではない。

## 現在のas4の到達点と位置付け

確認したas4/mainは [`1dad3c31b992505c7a7e6ea308801113e3702811`](https://github.com/uedakazushi/as4/commit/1dad3c31b992505c7a7e6ea308801113e3702811)。[研究方針](../plan_ja.tex)、[AGENTS.md](../../AGENTS.md)、[HANDOFF](../HANDOFF.md)、[CLASSIFICATION_ROUTE](CLASSIFICATION_ROUTE.md)を確認した。

通常gradedの標準14641型について、[全有限atlas](../proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)の `thm:global-classification-atlas`、[可構成性](../../papers/sections/as4-consequences.tex)の `cor:constructible-as-relation-locus`、[Koszul開性・有限判定](../proofs/MODULI_APOLAR_OPENNESS.tex)の `prop:moduli-apolar-open`、`cor:moduli-apolar-cutoff`、`thm:moduli-frobenius-koszul-open` は現行原稿の成果である。

以下の入力の目的は、特定の族の正則性や開性について、その全分類への依存を減らすことにある。全通常graded型の可構成性を未解決へ戻したり、分類を終えていないと解釈したりしない。対象は通常の次数付き代数であり、全indexed 14641型への拡張は以下の結果からは従わない。

## 固定した出典と確認状態

第1〜3節の固定出典は [as-decidability/main `2eb174b56f8ca7f215183735797fbdc8e178419d`](https://github.com/uedakazushi/as-decidability/commit/2eb174b56f8ca7f215183735797fbdc8e178419d)、数学版v0.35である。

| 内容 | 固定ソースとラベル |
| --- | --- |
| 相対strongly Noetherian性からの開性 | [strong-noetherian-openness.tex](https://github.com/uedakazushi/as-decidability/blob/2eb174b56f8ca7f215183735797fbdc8e178419d/papers/sections/strong-noetherian-openness.tex)、`thm:sno-koszul-open`、`cor:sno-local-neighbourhoods` |
| 曲線上の通常の相対Noetherian版 | [koszul-homology-openness.tex](https://github.com/uedakazushi/as-decidability/blob/2eb174b56f8ca7f215183735797fbdc8e178419d/papers/sections/koszul-homology-openness.tex)、`kho-curve-coherent-criterion`、`kho-curve-openness` |
| Koszul点の局所自由性と相対stalkのNoether性 | 上記二ファイルの `kho-koszul-stalk-flat`、`lem:sno-stalk-noetherian`、`cor:sno-koszul-stalk-noetherian` |
| 一変数中心上のClifford二次切断 | [ribbon-central-cut.tex](https://github.com/uedakazushi/as-decidability/blob/2eb174b56f8ca7f215183735797fbdc8e178419d/papers/sections/ribbon-central-cut.tex)、`rcc-clifford-central-line` |
| 任意可換(2,2)完全交叉での中心交叉を持つ切断 | [clifford-flag-recognition.tex](https://github.com/uedakazushi/as-decidability/blob/2eb174b56f8ca7f215183735797fbdc8e178419d/papers/sections/clifford-flag-recognition.tex)、`cfr-ci-central-intersection-recognition` |
| 四直線cycleへの全通常graded持上げ | 同ファイルの `cfr-all-lifts-recognition`、`cfr-locally-closed-as-locus`、中心像が独立な部分は `cfr-independent-center-recognition` |
| 中心交叉を自動とできない障害 | 同ファイルの `cfr-central-forcing-counterexample` |

出典側の[VALIDATION](https://github.com/uedakazushi/as-decidability/blob/2eb174b56f8ca7f215183735797fbdc8e178419d/research/VALIDATION.md)は、本文の証明、担当とは独立したAIによる論理点検、厳密な有限計算、組版を分けて記録する。`code/verify_clifford_flag_recognition.py` の実行とPASSは出典側で確認済みであり、trace式・Schur補・Cliffordノルム・量子外積の重なりと対合を検算している。本repoで全分類の依存を再監査したという記録ではない。形式証明、人間の独立査読、各認識命題の既出性・新規性は未確認である。

## 1. 分類に依存しないKoszul開性の十分条件

有限型基礎環R上の有限幅二次代数族Eで、E₀=R、各Eᵢが有限局所自由とする。相対二次双対A=E!がR上strongly right Noetherianなら、EのKoszul locusは開で、一様有限bar cutoffが存在する。全次数のR平坦性を先に仮定する必要はない。

証明はArtin–Small–Zhangの一般平坦性による有限層別化、相対Koszul複体の有限ホモロジー生成、各層での開性、全体の可構成性、bar条件の有限停止という順で進む。既知定理と一般原理の系であり、cutoffの具体値や算法はこの仮定だけからは与えない。曲線基底なら、通常の相対right Noetherian性で足りる。

適用の対象は**係数環上の相対代数**である。個々のfiberのNoether性やstrongly Noetherian性を代入しない。Koszul点では双対の各次数が局所環上自由となり、fiber双対がNoetherなら相対stalkもNoetherとなるが、共通の一つのZariski開近傍へ広がることは別の入力である。

as4での具体的な使い道は、`MODULI_APOLAR_OPENNESS.tex` の対象族のうち、係数環上のOre表示・PBW表示・有限加群模型等から相対強Noether性を独立に証明できる部分に、全分類を経由しない開性の別証明を与えることである。この仮定を全14641候補で証明したものではなく、既存の全域の開性証明を直ちに置き換えるものでもない。

一般の有限Frobenius族では相対双対のNoether性は自動でない。同出典 `prop:sno-ms-curve-nonnoetherian` は、McCullough–Seceleanuの(1,14,14,1)型を一つの有限自由曲線族にまとめ、任意に遅れる非Koszul障害から、その相対双対がどの非空開部分でも右Noetherでないことを導く。これは14641型の反例ではない。また `ex:sno-curvewise-insufficient` は、全ての有限型曲線への制限で開であることだけでは高次元基底の開性を保証できないという位相的障害を記録する。

## 2. 任意の可換二次完全交叉に対する中心像階数一以下の認識

標数零の代数閉体上でVを四次元とし、q₀,q₁をSym(V*)の二次正則列とする。

\[
S=\operatorname{Sym}(V^*)/(q_0,q_1),\qquad D=S^!.
\]

Dは中心二次元h,sの生成する多項式環k[h,s]上自由階数16のClifford代数である。Z₂=⟨h,s⟩を、この**指定された**二次中心部分空間とする。任意の二次元部分空間F⊂D₂について

\[
F\cap Z_2\ne0
\]

を仮定する。これはZ₂→(D/(F))₂の像の階数が高々一であることと同値である。このときE=D/(F)の次数0〜4の次元列14641と、次数4への全積対合の完全性は、E!の標準14641型AS正則性と同値である。

切断の正規性・正則性・E₅=0・有限次元性・Koszul性は仮定しない。低次数の条件から、Fの基底χ,ψを、χが中心正則、ψの像がD/(χ)で左右正則正規となるように取れる。χによる切断後の二次形式はq=λq₀+μq₁≠0であり、その階数が1、2、3、4のいずれでも同じ認識補題を使える。

これにより、as4のある六関係候補に対してSへの全射を独立に構成し、その双対の切断平面Fと指定中心Z₂の非零交叉を確かめれば、全次数の正規切断の構成を追加入力せずに正則性を認証できる。既存族の表示との同定はまだ行っていないため、特定の終端表の全係数域がこの仮定を満たすという記録にはしない。

## 3. 可換四直線cycleへの全通常graded持上げ

\[
 S_{\square}=k[x_1,x_2,x_3,x_4]/(x_1x_2,x_3x_4),
\]

\[
D_{\square}=k\langle a,b,c,d\rangle/
(a^2,b^2,c^2,d^2,ac+ca,ad+da,bc+cb,bd+db)
\]

とする。h=ab+ba、s=cd+dcは中心元である。任意の二次元F⊂(D□)₂に対し、E=D□/(F)の四次までの14641型Frobenius条件はE!のAS正則性と同値であり、Fの中に逐次正則正規二次列を回収できる。

これはS□へ全射する**全ての通常graded四生成元六二次関係候補**を扱う。候補空間Gr(2,8)のAS locusは、次数四までの有限rankと対合行列式による有効局所閉集合である。

指定中心の像が二次元のまま残る場合も含む。その部分では全候補が

\[
 F=\langle ba+qab,\ dc+rcd\rangle,
 \qquad q,r\in k^*\setminus\{1\}
\]

という形になる。この場合F∩Z₂=0であり、最初の切断を中心に取る方法では覆えない。例q=r=2は中心交叉の自動性を否定する。個々の量子外積代数や量子平面のtensor積は既知の構成であり、新しいAS4同型類の発見として扱わない。入力された全Fからこの構造を強制する認識命題の既出性は別途比較する。

## 4. 四次元以上の交換子関係を持つ全域での開性

[as-decidability v0.36 の固定本文](https://github.com/uedakazushi/as-decidability/blob/8e44f39f3420f3ac858567163126c5c392fb6467/papers/sections/commutative-ci-recognition.tex) の `ccir-main`、`ccir-defect`、`ccir-effective`、`ccir-hyperplane`、`ccir-four-commutators` を用いる。四生成元の六関係空間 R に対し、本研究の記号で c=dim(R∩Λ²V) とする。c≥4 では、通常graded二次双対の四次までの次元14641と全最高対合の完全性の下で、標準AS性は dim A₄=35 と同値である。失敗なら dim A₄≥36 で、二生成一平方関係の指数増大商がある。対称射影の二式が一次因子を共有するときは、三生成元多項式環への全射だけで四次対合から正則正規な一次核が回復する。真の中山の型を先に限定しない。

**本研究のapolar空間での具体的な帰結。** [一定縮約階数の命題](../proofs/MODULI_APOLAR_OPENNESS.tex) `prop:moduli-apolar-open` の仮定下で c≥4 に制限する。二次双対を F=A!、apolar代数を E と区別すると、AS locus は次の三つの階数開条件の共通部分である。

- dim F₃≤4
- dim F₄≤1
- dim A₄≤35

実際、F→E は全射であり、最初の二条件で四次まで同型となる。E の完全対合を F に移せるので第三条件で外部定理を適用できる。逆は標準AS分解から従う。F の関係挿入行列の必要階数は順に60,255以上、A の四次では221以上である。したがってこの部分では全終端被覆への依存を外せる。apolar代数と二次双対の同一視を二次だけで済ませない。

[四交換子のCY層](../proofs/CY_FOUR_COMMUTATORS.tex) `thm:cy-four-commutators-structure` の H 表示では、対称像は H_b,H_c の張る平面である。共通一次因子の有無で場合を分けずに上記の三条件を使える。既存のOre表示は構造・同型まで与え、四次判定だけからは得られない。c≤3 の全候補や全終端の既存計算を置き換える主張はしない。

**反例と検証。** `ccir-negative` の完全対合付き非AS例では c=4, dim A₄=38 である。apolarの階数だけで第三条件を省略しない。出典の `code/verify_commutative_ci.py` で一般係数二境界の102×121行列の階数85、反例の対合と次元、各枝の例を再現した。正規列回復をすべての候補に要求しない。新規性・形式証明・人間の査読は未確認。

## 5. 三交換子の中心型における七次障害の分類

[as-decidability v0.38 の固定本文](https://github.com/uedakazushi/as-decidability/blob/1ccdd4e0ba67988498566c46b37008170c92aa25/papers/sections/indexed-hyperplane.tex) の `ihp-cutoff`、`ihp-quotient`、`ihp-class` と [検算](https://github.com/uedakazushi/as-decidability/blob/1ccdd4e0ba67988498566c46b37008170c92aa25/code/verify_indexed_hyperplane.py) が出典。仮定は二次双対 F の幅四までの14641完全対合、ある四超平面の積での最高形式の消滅、対応する一次元による左右乗法の幅一単射性である。超平面は四位置で同じでもよい。

**CY の α 型への適用。** [三交換子の帰着](../proofs/CY_THREE_COMMUTATORS_REDUCTION.tex) の `thm:cy-three-alpha`、`eq:cy-three-alpha-relations` を用いる。a=0 への三関係の射影が独立なら、混合関係は中心関係三本だけなので dim aA₁=4。最高形式の表示では Ω も残る六項も a を含み、a の零化超平面で消える。従って一定縮約階数で apolar 商との一致を第4節の最初の二条件で確認した後は、外部の七次定理を使える。正則性だけなら商の三次形式の全非零切片が階数二以上かを検査できる。これは既存の商の四次行列の判定と両立する。元の四生成元代数の四次の次元一致とは違う条件である。

**七次で初めて落ちる具体的な部分。** 変数の衝突を避けて (a,b,c,d)=(t,x,y,z)、外部の五係数を (B,C,D,E,F₀) と書く。γ=1/2 とし、

H = tx²/2 + Bt²x − xyz − (y³+z³)/3 − Cty²/2 − Dt²y − Etz²/2 − F₀t²z

と取る。対称化した H の三偏微分を代入すると、ちょうど yz−xt−Bt², zx+y²+Cyt+Dt², xy+z²+Ezt+F₀t² を得る。全点で三偏微分は独立。この一致は γ[y,z]−Hₓ、γ[z,x]−Hᵧ、γ[x,y]−H_z の係数を比較して確認できる。商は既知の P9 型で指数増大する。元の代数は全点で U₆∖U₇ に属し、dim A₇=124、dim Tor₆ᶠ(k,k)₇=4 となる。実際の六次までのbar検査を通るので、三交換子のこの部分で必要な一様次数は七以上である。可換化が正則列で一次元どうしに非自明な零積がないという条件を加えても同じである。

この五係数族どうしでは通常graded同型も indexed 同型も同じ軌道条件であり、ζ³=1 が係数に重み (0,−1,−2,1,2) で作用する。これは負例の分類であり、既存の正則終端や公表計画には変更を加えない。他の三交換子型の上限を七と断定しない。

## as4側での限定的な適用手順

1. 通常gradedの六関係空間に共通基底で対称射影を施し、その階数を求める。twistの前後は別に評価する。
2. 階数二以下なら第4節の判定を使う。正規列自体が必要なときは第2・3節の仮定を追加で照合する。
3. 係数族では全許容係数を検査し、一般点の計算だけから特殊係数の正則性を推論しない。
4. 開性の別証明では、上の切断定理とは別に、必要な係数環上の相対Noether性またはstrongly Noetherian性を証明する。個別fiberの良さや形式近傍の良さでは置き換えない。

現行の非共有二平方有限チャートの十三イデアル・十二コロンの証明、全分類の可構成性、STATEの完了値・実行中の課題、登録検証を変更しない。既存終端との全係数同定が済むまでは、共通補題の候補と障害の参照先として利用する。

## 本入力の受入確認

2026-12-12に第4・5節の固定本文・定理ラベルと上表の出典、as4側の既存の可構成性・開性・cutoffの参照先、READMEから本ノートへの導線を確認した。第5節は出典側で五変数多項式行列と二つの有理点の照合を行った。今回の変更は本ノートとREADMEの外部入力リンクに限る。as4のTeX本文・計算コード・分類台帳は変更せず、as4側の組版・全登録検証は再実行していない。
