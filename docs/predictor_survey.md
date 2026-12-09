# Can the published B-cell epitope predictors be run here?

Kwangkook Lee

Stage one of the evaluation harness is not a measurement, it is a feasibility
check. Before any head-to-head comparison against the frozen footprint label
set, each candidate predictor has to clear six hurdles: its code has to be
obtainable, it has to install and run in bulk rather than one submission at a
time, its weights have to be available, its input has to be something we hold,
its output has to be a per-residue continuous score — a binary call cannot
produce an ROC curve — and its training set has to be identifiable, because a
predictor trained on a structure in our label set cannot be scored against that
structure.

The nine methods in the first group are the ones benchmarked by Cia, G.,
Pucci, F. & Rooman, M. (2023) Critical review of conformational B-cell epitope
prediction methods. *Brief. Bioinform.* **24**(1), bbac567,
doi:10.1093/bib/bbac567. The five in the second group were published after
it. The table records what was verified and how. Where a cell rests on
the paper or the repository rather than on a live check of the service, it says
so, because much of the hosting is unreachable from this environment.

## What this environment can and cannot reach

Reachability was measured once per host. The proxy answers a denied host with
`CONNECT tunnel failed, response 403`, which is a policy decision and not
evidence about the host, so a denial here says nothing about whether the
service is still alive. Denials were not retried.

| Host | Result | What it gates |
| --- | --- | --- |
| `github.com` (git protocol) | reachable | BepiPred-3.0, DiscoTope-3.0, SEMA 2.0, CBTOPE datasets |
| GitHub REST API | 403 | repository metadata, release assets |
| `opig.stats.ox.ac.uk` | reachable | EpiPred pages |
| `pypi.org` | reachable | no predictor is packaged there (all five names probed returned 404) |
| `services.healthtech.dtu.dk` | 403 | BepiPred-2.0, DiscoTope 2.0, BepiPred-3.0 standalone + datasets |
| `tools.iedb.org`, `downloads.iedb.org` | 403 | ElliPro standalone |
| `bidd2.nus.edu.sg` | 403 | SEPPA 3.0 |
| `biosig.lab.uq.edu.au` | 403 | epitope3D web server and API |
| `www.ibi.vu.nl` | 403 | SeRenDIP-CE source and datasets |
| `sysbio.unl.edu` | 403 | EPSVR server and training set |
| `pepito.proteomics.ics.uci.edu` | 403 | BEpro server |
| `sema.airi.net` | 403 | SEMA 2.0 web interface |
| Sbercloud OBS bucket | 403 | SEMA 2.0 weights |
| `zenodo.org` | 403 | SEMA 2.0 and CBTOPE deposits |
| `journals.plos.org` | 403 | MsgaBpred data-availability field |

## The survey

`ROC` in the output column marks a per-residue continuous score, from which an
ROC-AUC can be computed. `비교 불가` marks a method whose accessible output
carries no per-residue score.

| 방법 | 코드 공개 (저장소 / 라이선스) | 이 환경에서 대량 실행 | 가중치·모델 파일 | 입력 | 출력 | 학습 데이터 공개 |
| --- | --- | --- | --- | --- | --- | --- |
| BepiPred-2.0 | 저장소 없음. 논문이 DTU 내려받기 페이지를 안내. 라이선스 미확인 | 아니오 — 배포본 호스트 거부. 웹서버는 제출당 50서열 상한 | DTU 배포본 안에 포함(받지 못함) | 서열 (FASTA, 10–6000 aa) | 잔기별 확률 + 임계값, 웹은 JSON/CSV — **ROC** | 아니오 — 별도 기탁 없이 Supplementary |
| CBTOPE | `github.com/raghavagps/cbtope` — **데이터셋만**, 코드·가중치 없음. MIT 파일이나 저작권 줄이 개인명이라 원저자 배포본인지 불확실 | 아니오 — 웹서버만, 호스트 거부 | 없음 | 서열 | SVM 점수 + 임계값(논문이 ROC/AUC를 보고) — **ROC**, 단 점수 접근은 웹서버 경유 | **예** — 187 비중복 사슬·2,261 접촉 잔기, 세 데이터셋이 저장소에 있음 |
| SEPPA 3.0 | 저장소 없음. 웹서버 2곳 | 아니오 — 호스트 거부. 단 웹서버가 배치 제출 지원 | 없음 | 구조 — PDB ID + 사슬명, 또는 로컬 PDB (사슬 단위) | 잔기별 점수 파일 내려받기 — **ROC** | 아니오 — 가용성 항목에 사례 구조 PDB 5IF0, 5TLK 뿐 |
| DiscoTope 2.0 | 저장소 없음. DTU 웹서버 | 아니오 — 호스트 거부 | 해당 없음 — propensity 합과 half-sphere exposure의 결합, 계수는 논문에 기술 | 구조 (PDB) | 잔기별 연속 propensity + 임계값 — **ROC** | 논문이 DTU supplementary 경로를 명시(호스트 거부) |
| ElliPro | **standalone 배포 있음** — `tools.iedb.org/ellipro/download`. 비영리·학계 무료, 산업 사용은 IEDB 유료 라이선스. Linux CLI | 호스트 허용 + 라이선스 확보 시 **가능**. standalone은 템플릿 탐색만 빠지고 웹과 동일 출력 | 해당 없음 — 기하 기반(protrusion index + 클러스터링) | 구조 (PDB). 서열 입력용 템플릿 탐색은 standalone에서 제외 | 잔기별 점수 열람·내려받기 — **ROC** | 해당 없음 — 학습 모델이 아니므로 누출 위험이 구조적으로 없음 |
| EPSVR | 저장소 없음. 논문 Availability: C++/Perl, **"free for academics / 비학계는 라이선스 필요"** | 아니오 — 호스트 거부 | SVR 모델, 서버에 포함 | 구조 | 잔기별 SVR 점수 — **ROC** | **예** — 논문이 `sysbio.unl.edu/services/EPSVR/training.tar.gz`를 명시(호스트 거부) |
| BEpro (PEPITO) | 저장소 없음. 웹서버만 | 직접 배포본 없음. 다만 DiscoTope 2.0 저자들이 논문 기술만으로 Python 재구현 후 서버 출력과 r²=1.00 일치를 확인 — 알고리즘은 재현 가능(그 스크립트는 미배포) | 해당 없음 — propensity × half-sphere exposure 가중합, 계수는 논문 | 구조 | 잔기별 연속 점수 — **ROC** | 확인 못 함 — PMC 사본 없음, 출판사 호스트 거부 |
| epitope3D | 저장소 없음. 웹서버 + REST API | 아니오 — 호스트 거부 | 없음 | 구조 (PDB) | 웹 CSV는 epitope/non-epitope **이진**이나, API는 잔기별 numeric score를 함께 반환 — API 경유 **ROC**, CSV만이면 **비교 불가** | 확인 못 함 — PMC 사본 없음 |
| EpiPred | 논문 Availability는 OPIG resources. SAbPred에 "Download (Python 3)" 링크가 있으나 그 경로가 새 SAbDab2 사이트에서 404(HTTP 200, 렌더 결과가 404 페이지). OPIG가 "적극적 유지 안 함, 폐기 예정", EpiPred는 2022-05-30 유지 종료 표기 | 아니오 — 배포본을 받을 수 없음 | 받을 수 없음 | **구조 + 항체** — 주어진 항체에 특이적인 에피토프를 예측, 항체 상동 모델도 입력 가능 | 항원 표면 **패치 순위** — 잔기별 점수가 아니므로 **비교 불가** (아래 주석) | 확인 못 함 |
| BepiPred-3.0 | **라이선스가 모순됨** — 저장소 README 는 "비영리 학술 이용 자유, 영리 목적은 별도 라이선스 필요"라 적었고, `pip/Version12_7/BP3/LICENSE` 는 MIT 다. 상업 주체에게는 README 가 지배한다고 보아야 함. 논문 가용성 항목은 저장소가 아니라 DTU·biolib 웹서버만 적음 | **아니오(현 상태)** — 코드·가중치는 받았으나 ESM-2 인코더를 받을 수 없음: `dl.fbaipublicfiles.com` 과 `huggingface.co` 모두 정책 거부. torch 도 미설치(PyPI 로 설치 가능) | **저장소 안에 있음** — `bp3/BP3Models/BP3C50IDFFNN/Fold1–5.pt`, `BP3C50IDSeqLenFFNN/Fold1–5.pt` | 서열 (FASTA) | 앙상블 양성 확률, 임계값 기본 0.1512, rolling window 9 — **ROC** | 아니오 — 저장소에는 예제 항원만. 논문은 "standalone software including datasets"가 DTU·biolib에 있다고 하며 두 호스트 모두 거부 |
| DiscoTope-3.0 | `github.com/Magnushhoie/discotope3_web` — **CC BY-NC 4.0 (비상업)**. ⚠ 상업 주체에게는 라이선스 저촉 | **가능** — 27 MB, `setup.py`, `--pdb_dir`/ZIP/`--list_file` 대량 입력, GPU에서 사슬당 1초 미만. ESM-IF1 필요 | **저장소 안에 있음** — `models.zip`, `models/gam_*.pkl` | 구조 (PDB; 실측 또는 AlphaFold, `--struc_type`). **기본값은 사슬을 단일 PDB로 분리 처리**, 조립체는 `--multi_chain_mode` | 잔기별 연속 epitope propensity (CSV) — **ROC** | 아니오 — 가용성 항목이 "본문·Supplementary에 포함". 저장소 `data/`에는 시험셋 목록과 예제만 |
| SEMA 2.0 | `github.com/AIRI-Institute/SEMAi` + Zenodo. **라이선스 불명확** — LICENSE 파일 없음, README는 MIT이라 적었으나 저작권 줄이 타 프로젝트 보일러플레이트 | 코드·환경은 가능(226 MB, `setup.sh`로 conda env). **가중치 호스트가 거부되어 현재 불가** | **저장소에 없음** — Sbercloud OBS의 `.pth` 5개씩(1D·3D). 그 호스트, `sema.airi.net`, zenodo.org 모두 거부 | SEMA-1D = 서열(ESM-2 3B 앙상블), SEMA-3D = 구조(SaProt inverse folding, foldseek 바이너리 동봉) | 항체 잔기와의 기대 접촉 수의 log 스케일 점수 — **ROC** | **예, 저장소 안에** — `data/sema_2.0/train_set.csv`(13 MB)·`test_set.csv`, `sema_1.0`도 함께 |
| SeRenDIP-CE | 논문 Availability: "Webserver, source code and datasets at `www.ibi.vu.nl/programs/serendipwww/`". GitHub에 해당 저장소 없음. 라이선스 미기재 | 아니오 — 호스트 거부 | random forest 5-fold 모델, 위 배포본에 포함(받지 못함) | **서열만** | 위치별 5-fold 평균 모델 점수 — **ROC** | **예**(위 배포본) — SAbDab 기반 에피토프 데이터셋 + 헤테로다이머 PPI 데이터셋. 받지 못함 |
| MsgaBpred | **전문에 코드·데이터 가용성 진술과 저장소 주소가 없음.** 본문의 저장소는 ColabFold뿐이며 MsgaBpred 자체가 아님. PLOS 별도 가용성 필드는 호스트 거부로 미확인 | 확인된 배포본 없음 | 없음 | 서열 → **AlphaFold3 예측 구조** + ESM-C + ESM-IF1. AF3 가중치가 제한 라이선스라 대량 실행에 구조적 장벽 | MLP 최종 예측, AUC·AUPR을 보고하므로 연속 점수 — 실행 가능하다면 **ROC** | 확인 못 함. 시험셋은 DiscoTope3_Foldx / _Solved / _Af2 |

## Notes that the table cannot hold

**EpiPred is a different task, not a weaker predictor of the same one.** It
predicts the epitope *of a given antibody* and ranks patches on the antigen
surface. Our label set is keyed by antigen and unions the footprints of every
antibody solved against it, so there is no single antibody to condition on and
no per-residue score to threshold. Scoring it against our labels would require
either supplying each cognate antibody separately and comparing per antibody,
which is a different experiment from the one the harness is built for, or
flattening its patch ranking into residue scores, which is an extrapolation we
would be inventing. Either way the comparison is not the one the other
thirteen methods enter.

**epitope3D's two output paths differ in kind.** The downloadable results table
labels each residue epitope or non-epitope; the documented REST API returns a
numeric score alongside the label. An ROC-AUC therefore exists only through the
API. Neither path is reachable from here, so this rests on the published API
documentation.

**SEMA 2.0 is the only method whose training labels we can inspect, and its
definition coincides with ours.** Its binary label uses a 4.5 Å contact cutoff
— the same cutoff as our footprints — while its continuous label counts
contacts within 8 Å and 16 Å shells, with unresolved positions masked at −100.
Its train and test CSVs are in the repository and carry `pdb_id_chain`, so
leakage against our label set can be checked position by position rather than
argued. For every other method the training set is either absent, behind a
denied host, or only in supplementary material, which means leakage control has
to fall back on the entry-level exclusion the papers describe.

DiscoTope-3.0 describes that exclusion precisely enough to reuse even without
its data: its external test set keeps only complexes deposited after April 2021
and drops any antigen above 20% sequence identity to the training sets of
DiscoTope-3.0, ScanNet or BepiPred-3.0, measured with MMseqs2. A 20% identity
floor is far below the 70% threshold our transfer step uses, so a predictor
filtered that way can still have seen a close relative of one of our antigens;
the two thresholds answer different questions and neither substitutes for a
direct check against the training identifiers.

**Licences bear on a commercial affiliation in four places.** DiscoTope-3.0
is CC BY-NC 4.0, which excludes commercial use. ElliPro's standalone is free
for non-profit and academic use with industry use at a fee through IEDB.
EPSVR's paper states the same split in its own words. BepiPred-3.0 belongs on
this list too, and the first version of this table was wrong to place it
outside: its repository README states that the code and data are free for
academic groups for non-commercial purposes and that a for-profit application
requires a separate licence from DTU, while an MIT file sits three directories
down under `pip/Version12_7/BP3/`. The README is the specific, later and
more prominent statement, so a commercial user should treat the tool as
licence-restricted until DTU says otherwise.

**Two repositories have licence provenance problems.** SEMA 2.0 ships no
LICENCE file; its README claims MIT while the copyright line names an unrelated
party, so the grant is not actually established. The CBTOPE repository carries
an MIT file whose copyright line names an individual, and holds only datasets
re-wrapped as RTF, which does not look like the authors' original 2010
distribution. Neither should be relied on as licensed until confirmed with the
authors.

**BEpro is the one unreachable method that is nonetheless reproducible.** The
DiscoTope 2.0 authors reimplemented it in Python from the published description
and reported perfect correlation (r² = 1.00) with the BePro server across
several structures. Its score is a weighted sum of propensity and half-sphere
exposure with coefficients given in the paper. The same is true of DiscoTope
2.0 and of ElliPro's geometry: these are specified methods rather than trained
black boxes, so an unreachable server does not put them out of reach.

**The newer successors were not part of the brief but bear on it.** CBTOPE2
(`github.com/raghavagps/cbtope2`) ships `standalone.py`, `models.zip` and
train/test CSVs, but carries no licence, needs a local PSI-BLAST and mkdssp,
and calls `api.esmatlas.com` for structure prediction — with TLS verification
switched off in its own source, which we would not run as written.

## Where this leaves stage one

One method installs and runs here today: **DiscoTope-3.0** (weights in the
repository, structure input, but non-commercial). **BepiPred-3.0** and
**SEMA 2.0** have their code and, for BepiPred-3.0, their own weights in hand,
but neither can run until a blocked host is opened: BepiPred-3.0 needs the
ESM-2 650M encoder from `dl.fbaipublicfiles.com` (or `huggingface.co`), and
SEMA 2.0 needs its ensemble from the Sbercloud bucket. SEMA 2.0 remains the
only one whose training labels we can audit against our own. Four more become
available if their hosts are allowed: **ElliPro** and
**EPSVR** with a licence, **SeRenDIP-CE** as source, **BepiPred-2.0** and
**DiscoTope 2.0** as DTU packages. Three are specified well enough to
reimplement rather than download: **DiscoTope 2.0**, **BEpro**, **ElliPro**.
Four are web-service-only with no obtainable code: **CBTOPE**, **SEPPA 3.0**,
**epitope3D**, and **MsgaBpred**, whose paper names no distribution at all.
**EpiPred** is excluded on task mismatch rather than on availability.
