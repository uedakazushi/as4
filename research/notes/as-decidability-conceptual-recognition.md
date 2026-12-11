# as-decidabilityからの概念的認識の入力

2026-12-12 / 外部入力版1。

本ノートは、as4の全分類を用いずに正則性を認識するための一般原理と、指定された可換完全交叉への全持上げについての結果を参照する。一般定理とその証明の正本はas-decidability、as4の具体的な族への適用・分類・同型判定の正本は本repoとする。既存の全分類・全成分・公表工程を変更するものではない。

## 現在のas4の到達点と位置付け

確認したas4/mainは [`f8965aec456812f369e91eef566f478e5fbd5087`](https://github.com/uedakazushi/as4/commit/f8965aec456812f369e91eef566f478e5fbd5087)。[研究方針](../plan_ja.tex)、[AGENTS.md](../../AGENTS.md)、[HANDOFF](../HANDOFF.md)、[CLASSIFICATION_ROUTE](CLASSIFICATION_ROUTE.md)を確認した。

通常gradedの標準14641型について、[全有限atlas](../proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)の `thm:global-classification-atlas`、[可構成性](../../papers/sections/as4-consequences.tex)の `cor:constructible-as-relation-locus`、[Koszul開性・有限判定](../proofs/MODULI_APOLAR_OPENNESS.tex)の `prop:moduli-apolar-open`、`cor:moduli-apolar-cutoff`、`thm:moduli-frobenius-koszul-open` は現行原稿の成果である。

以下の入力の目的は、特定の族の正則性や開性について、その全分類への依存を減らすことにある。全通常graded型の可構成性を未解決へ戻したり、分類を終えていないと解釈したりしない。対象は通常の次数付き代数であり、全indexed 14641型への拡張は以下の結果からは従わない。

## 固定した出典と確認状態

一般理論側の固定出典は [as-decidability/main `2eb174b56f8ca7f215183735797fbdc8e178419d`](https://github.com/uedakazushi/as-decidability/commit/2eb174b56f8ca7f215183735797fbdc8e178419d)、数学版v0.35である。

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

一般の可換(2,2)完全交叉で中心像が階数二となる場合、任意indexedの持上げ、全14641候補の被覆はこの定理の範囲外である。

## as4側での限定的な適用手順

現在の公表工程を保ち、既存証明の依存を減らす具体的な候補が見つかったときに次の順で使う。

1. 対象の六関係空間から、指定した可換(2,2)完全交叉Sへの全射を明示し、双対F⊂S!₂を求める。中山の符号・twist・同型の規約はas4側へ合わせる。
2. 一般CIならF∩Z₂≠0を有限rankで確認する。Sが四直線cycleなら中心像の階数にかかわらず全持上げの定理を使える。
3. 双対の次数0〜4と全最高次数対合を厳密に検証し、その**全許容係数域**で新しい認識が既存の正則性証明を覆うことを確認する。未確認の境界や他の商へ延長しない。
4. 開性の別証明では、上の切断定理とは別に、必要な係数環上の相対Noether性またはstrongly Noetherian性を証明する。個別fiberの良さや形式近傍の良さでは置き換えない。

本入力だけを理由に、現行の非共有二平方有限チャートの十三イデアル・十二コロンの証明、全分類の可構成性、STATEの完了値・実行中の課題、登録検証を変更しない。既存終端との全係数同定が済むまでは、共通補題の候補と障害の参照先として利用する。

## 本入力の受入確認

2026-12-12に固定出典の四ソースと上表の定理ラベル、as4側の既存の可構成性・開性・cutoffの参照先、READMEから本ノートへの導線を確認した。今回の変更は本ノートとREADMEの外部入力リンクに限る。as4のTeX本文・計算コード・分類台帳は変更せず、as4側の組版・全登録検証は再実行していない。
