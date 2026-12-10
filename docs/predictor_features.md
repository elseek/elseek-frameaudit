# What the surveyed predictors take as input

`feature_survey.md` carries a column headed "Carried by which predictor",
and every entry in it is a claim about somebody else's method. This document
is the working behind that column for the three quantities where the claim
matters most: the crystallographic B-factor and its within-chain
standardisation, half-sphere exposure, and the two different things called a
protrusion index. Those three are where `feature_survey.md` asserts either
that a published method carries the quantity or that none does, and an
assertion of that shape has to be checkable without re-reading ten papers.

Ten methods are covered, the nine structure- or sequence-based predictors
`predictor_survey.md` surveys that return a per-residue score, plus SEMA 2.0.
Several of the ten take a structure and several take a sequence; the second
table says which for each.

**What is outside the scope.** The propensity-scale tools of the IEDB
Analysis Resource — Chou and Fasman beta-turn, Emini surface accessibility,
Karplus and Schulz flexibility, Kolaskar and Tongaonkar antigenicity, Parker
hydrophilicity — are not surveyed here. A published scale is not a predictor
with an input feature set to enumerate: its input is the twenty values
themselves, run as a sliding window over the sequence, so asking whether it
takes a B-factor or a half-sphere count has no answer to look up. Those five
are accounted for in `feature_survey.md`, which carries the scale tables this
work computes and the source each was checked against. A `-` in this document
is therefore a statement about the ten methods named here and not a statement
about what the IEDB offers.

## How a cell here was established

Three kinds of source, in this order of preference.

1. **The full text**, where the publisher deposits it openly. Nine of the
   ten papers were read this way.
2. **The distributed source**, where the method ships code. Two were read
   this way as well as from the paper, and in one case the code says
   something the paper's wording leaves open.
3. **The title and the summary alone**, where neither of the above is
   reachable. One method rests on this and the table says so.

`확인 못 함` means the source was not reached. It is not a finding that the
method does not use the quantity, and it is never filled in from the
method's lineage or from what a similar method does.

Two hosts refused: the publisher of one paper answers an automated request
with a challenge page, and the host that serves that method's own preprint
copy is refused by this environment's network policy, which
`predictor_survey.md` records for the same host. Neither refusal was
retried.

## The three quantities

`-` is a verified absence: the paper and, where it exists, the code name
every input feature, and the quantity is not among them.

| 방법 | B-factor 또는 그 정규화 값 | half-sphere exposure | 돌출도 (ellipsoid PI / CX) | 근거 |
| --- | --- | --- | --- | --- |
| BepiPred-2.0 | - | - | - | doi:10.1093/nar/gkx346, "Training a random forest prediction model" |
| BepiPred-3.0 | - | - | - | doi:10.1002/pro.4497, "Residue encodings" and "Feature engineering: adding sequence lengths improves performance"; code `bp3/bepipred3.py:34` and `:74` |
| DiscoTope-2.0 | - | **후보였으나 채택되지 않음** — 다섯 표면 측도 중 하나로 시험되고, 출시 모델은 upper half-sphere 이웃 수(UHS)를 쓴다 | - | doi:10.1371/journal.pcbi.1002829, "Predictions by surface measures" 와 "Using surface measures for epitope prediction" |
| DiscoTope-3.0 | **예측 구조에 한해 읽는다. 그때 그 값은 pLDDT 이고, 실측 구조에서는 모델이 보기 전에 100 으로 덮어쓴다** | - | - | doi:10.3389/fimmu.2024.1322712, Table 1 과 "Feature calculation and data filtering"; code `discotope3/make_dataset.py:738-741` 와 `discotope3/main.py:838-842` |
| SEPPA 3.0 | - | - | - | doi:10.1093/nar/gkz413, "Algorithm of SEPPA 3.0" Step 2-4 |
| ElliPro | - | - | **예 — ellipsoid PI. 열 가지 중 돌출도를 쓰는 유일한 방법이고, CX 가 아니라 ellipsoid 쪽이다** | doi:10.1186/1471-2105-9-514, "ElliPro Method" |
| EPSVR | - | - | - | doi:10.1186/1471-2105-11-381, "Background" 와 "Support Vector Regression / Training procedure" |
| BEpro (PEPITO) | 확인 못 함 | **예 — 여러 거리에서의 HSE 가 두 축 중 하나다** | 확인 못 함 | doi:10.1093/bioinformatics/btn199, 제목과 요약. 전문 미열람 |
| SEMA 2.0 | - | - | - | doi:10.1093/nar/gkae386, "SEMA-1D ensemble" 와 "SEMA-3D ensemble" |
| epitope3D | 확인 못 함 | 확인 못 함 | 확인 못 함 | doi:10.1093/bib/bbab423, 요약만. 전문 미열람 |

## Every input feature, and what kind of structure

| 방법 | 입력 | 구조의 출처 | 입력 특징 전부 | 근거 |
| --- | --- | --- | --- | --- |
| BepiPred-2.0 | 서열 (FASTA) | 좌표 파일을 열지 않는다. 학습 라벨만 결정 구조에서 왔다 | 잔기 부피, hydrophobicity, polarity, 그리고 NetSurfP 가 **예측한** RSA 와 이차구조. 창 9 로 이웃까지, 더해서 항원 전체 부피. 합쳐 46 변수. random forest 회귀, 출력에 창 9 이동평균 | doi:10.1093/nar/gkx346, "Training a random forest prediction model"; 입력은 "In order to use BepiPred-2.0 ... the user only needs the sequences" |
| BepiPred-3.0 | 서열 (FASTA) | 좌표 파일을 열지 않는다 | ESM-2 650M 잔기 임베딩(1280), 그리고 출시 모델에서는 항원 서열 길이 하나를 덧붙여 1281. NetSurfP-3.0 예측 RSA 는 시험했고 최종 모델에 넣지 않았다 | doi:10.1002/pro.4497, "Residue encodings" 와 "Feature engineering"; code `bp3/bepipred3.py:34` (1281) 와 `:74` (1280) |
| DiscoTope-2.0 | 구조 (PDB) | 결정 구조. 학습·시험 모두 항체-항원 복합체에서 잘라낸 항원 | 9-mer 창의 epitope/non-epitope log-odds propensity 를 공간 이웃에서 합한 값, 그리고 표면 측도 하나의 가중합. 표면 측도로 FS, UHS, HSE, RSA, Ta 다섯을 시험해 UHS 를 골랐다 | doi:10.1371/journal.pcbi.1002829, "Using surface measures for epitope prediction" 와 "Combining log-odds and surface measure" |
| DiscoTope-3.0 | 구조 (PDB) | **결정 구조와 AlphaFold2 예측 구조 양쪽.** 어느 쪽인지가 이진 입력 특징으로 모델에 들어간다 | ESM-IF1 inverse-folding 임베딩(512), 서열 one-hot(20), 항원 길이(1), pLDDT(1), 구조 종류 플래그(1), Shrake-Rupley RSA(1) | doi:10.3389/fimmu.2024.1322712, Table 1; code `discotope3/make_dataset.py:571-576` 와 `:755-762` |
| SEPPA 3.0 | 구조 — PDB ID + 사슬명, 또는 업로드한 PDB | 결정 구조. 예측 구조를 받는다는 언급이 없다 | 여섯 파라미터: unit triangle propensity index, 상대 ASA preference, glycosylation triangle 비율, clustering coefficient, 통합 AAindex 값, glycosylation 관련 AAindex. logistic regression 으로 합치고 보정 | doi:10.1093/nar/gkz413, "Algorithm of SEPPA 3.0" 와 "Input" |
| ElliPro | 구조 (PDB ID 또는 업로드) 또는 서열 | 결정 구조. **서열로 넣으면 PDB 를 BLAST 로 찾고, 맞는 것이 없으면 MODELLER 가 구조를 예측해 그 위에서 계산한다** | 세 알고리즘뿐: 사슬 전체를 타원체로 근사, 잔기별 PI(잔기가 타원체 밖으로 처음 나가는 백분위, 질량중심 기준), PI 와 거리 문턱으로 이웃 잔기 군집화. 학습이 없다 | doi:10.1186/1471-2105-9-514, "The tool input", "3D Structure Modeling", "ElliPro Method" |
| EPSVR | 구조 | **비결합 결정 구조.** 항원의 비결합 구조가 없는 복합체는 학습셋에서 빠졌고, 시험셋은 복합체가 없는 항원만으로 짰다 | 여섯 속성: residue epitope propensity, conservation score, side chain energy score, 중심 잔기의 contact number, surface planarity score, 이차구조 조성. 표면 패치(중심 잔기 + 공간상 가까운 19 개) 단위로 SVR | doi:10.1186/1471-2105-11-381, "Background", "Datasets / Training set", "Prediction procedure" |
| BEpro (PEPITO) | 구조 | 확인 못 함 | 아미노산 propensity 점수와 여러 거리 문턱에서의 half-sphere exposure 의 조합. 그 두 축 외에 무엇이 더 있는지는 전문을 보지 못해 확인 못 함 | doi:10.1093/bioinformatics/btn199, 제목과 요약 |
| SEMA 2.0 | SEMA-1D 은 서열, SEMA-3D 은 구조(PDB ID 또는 업로드한 PDB) + 서열 | SEMA-3D 의 epitope 모델은 PDB 결정 구조로 학습했다. AlphaFold SwissProt 구조는 별도의 구조비교 보조 모델 학습에만 쓰였다 | SEMA-1D: ESM-2 3B 임베딩 앙상블. SEMA-3D: SaProt 앙상블 — 구조는 Foldseek 3Di 어휘 20 토큰으로 인코딩되고, 그 토큰은 두 backbone 조각의 여섯 CA 좌표에서 나온 각도 일곱, CA 유클리드 거리, 서열 거리 특징 둘에서 유도된다 | doi:10.1093/nar/gkae386, "SEMA-1D ensemble", "SEMA-3D ensemble", "Epitope prediction" |
| epitope3D | 구조 (PDB) — `predictor_survey.md` 가 웹서버 문서에서 기록 | 확인 못 함 | 확인 못 함. 요약이 말하는 것은 epitope/non-epitope 영역을 그래프로 모델링해 거리 패턴을 특징으로 쓴다는 것까지다. 그 그래프가 무엇을 노드와 간선으로 세는지, 어떤 보조 속성이 붙는지는 읽지 못했다 | doi:10.1093/bib/bbab423, 요약 |

## Notes the tables cannot hold

**DiscoTope-3.0 is the only one of the ten that reads the B column, and it
reads it only when the column is not a B-factor.** `make_dataset.py` takes
one value per residue out of the column, then, where the input is not an
AlphaFold model, replaces the whole vector with a constant before the
feature tensor is built:

`discotope3/make_dataset.py:735-741`, quoted as the file has it:

```python
            # Struc_type 1 and pLDDTs set to B-factors only if AlphaFold structure
            if self.structure_type == "alphafold":
                struc_type = 1
            else:
                struc_type = 0
                pdb_bfacs = np.full(len(IF1_tensor), 100)
```

One column of the feature tensor therefore holds two different things: the
model's own per-residue confidence when the input is a predicted structure,
and the constant 100 when the input is a solved one, so a single name covers
a measurement in one case and no measurement at all in the other.

`pdb_bfacs` is the vector that `:743-748` concatenates into the tensor as its
`L x 1` column, and `main.py` does the same on the command-line path. So for a solved structure
the displacement parameters are discarded, and for a predicted structure
what occupies that slot is the model's confidence in its own backbone. The
paper states it in one line under "Feature calculation and data filtering";
the code is where it is unambiguous.

**Half-sphere exposure was a candidate and not a conclusion for
DiscoTope-2.0.** Five surface measures were trained and tested: full-sphere
neighbour count, upper half-sphere neighbour count, half-sphere exposure as
Hamelryck defined it, RSA, and a neighbour-count/RSA hybrid. All five had
comparable power alone. The two that improved the combined model were UHS
and RSA, and the released method combines the log-odds score with UHS. The
scoring functions and the swept radii are in that paper's supplementary
tables; `feature_survey.md` records the combination and the per-fold radius
optima from there, and those two figures were not re-read when this document
was written.

**BEpro is the method that most clearly carries the quantity and the one
with the least of it verified.** Half-sphere exposure at multiple distance
thresholds is in the paper's title and named again in its summary as one of
the two things the predictor combines, so that cell is not in doubt. What is
not established is whether anything else enters, and whether the
distributed version differs from the description. `predictor_survey.md`
records that the DiscoTope-2.0 authors reimplemented it from the published
description and reported agreement with the server, which makes the
algorithm recoverable without the server but does not make its full input
list readable from here.

**Neither of the two protrusion indices is carried by more than one
method.** ElliPro's is the ellipsoid index of Thornton and colleagues,
modified to use the residue centre of mass; it is global, since one
ellipsoid is fitted to the whole chain. The CX index of Pintar and
colleagues, which is local and density-derived, appears in none of the ten.
Two measures sit near protrusion without being it: EPSVR's contact number
of the central residue and surface planarity score, and SEPPA 3.0's
clustering coefficient. Those are density and compactness measures. Calling
any of them a protrusion index would make the row say something the papers
do not.

**Four of the ten never open a coordinate file.** BepiPred-2.0 and
BepiPred-3.0 take sequence only, and SEMA-1D is the sequence half of SEMA
2.0; BepiPred-2.0 reaches structural quantities by predicting them from
sequence with NetSurfP, which makes its RSA a predicted RSA and not a
measured one. ElliPro will build a structure with MODELLER when the input is
a sequence it cannot find in the PDB, so a prediction can enter there too,
by a different route and only on that path.

**SEMA-3D encodes the backbone and nothing else.** Its structural modality
is a 3Di token per residue, derived through Foldseek from CA coordinates of
backbone fragments. There is no stage at which a per-atom column of the file
is read, so the absence of a B-factor there follows from the encoding and
not only from the absence of the word.

## 확인 못 함, and why

| 무엇 | 왜 | 무엇을 하면 확인되나 |
| --- | --- | --- |
| epitope3D 의 입력 특징 목록 | 출판사 호스트가 자동 요청에 챌린지 페이지를 돌려주고, 저자 기관이 올린 사본의 호스트는 이 환경의 정책이 거부한다. 공개 전문 보관본도 없다 | 그 두 호스트 중 하나가 열리면 Methods 한 절로 끝난다 |
| BEpro 의 propensity·HSE 외 입력, 그리고 입력 구조의 종류 | 전문의 공개 사본이 없다 | 같다 |
| DiscoTope-2.0 의 UHS 결합 계수와 반경 | 그 값들은 보조 표에 있고, 이 문서를 쓸 때 다시 열지 않았다. `feature_survey.md` 가 앞서 읽어 기록해 둔 값을 그대로 쓴다 | 그 보조 표를 다시 열어 두 문서를 대조한다 |
| SEPPA 3.0 과 epitope3D 가 예측 구조를 받는지 | 두 논문 모두 그 경우를 말하지 않는다. 말하지 않은 것을 받지 않는다고 적을 수는 없다 | 서버 문서 또는 배포본. 둘 다 호스트가 거부 중이다 |

## Conclusion

Of the ten methods, exactly one carries a protrusion index and it is the
ellipsoid one, exactly one carries half-sphere exposure as a shipped input
with a second having tested it and chosen a plainer neighbour count
instead, and not one carries the crystallographic B-factor or any
normalisation of it — the single method that reads that column discards it
for solved structures and finds a model confidence score there for
predicted ones.

## The grid this document is read as

The ten methods against the eleven features `feature_survey.md` scores, one
cell per pair, are in `analysis/feat/table_one.txt`, with the per-cell
locators in `analysis/feat/table_one.tsv`. Both are built by
`analysis/feat/table_one.py`, which checks every cell's quotation against
this file before it writes a line, so a sentence removed here stops the
table from building rather than leaving a cell standing on nothing. What
that grid cannot hold is listed under it: that the half-sphere verdict of
this document is one verdict split across three columns there, that one of
those columns is a quantity one of the ten methods defines, that an input
list naming a propensity without naming its table leaves a scale cell open,
and two places where this document reads its own `확인 못 함` as an absence.
