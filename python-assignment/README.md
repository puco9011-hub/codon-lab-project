# 코돈 선택과 조기 종결

대학 ‘프로그래밍기반데이터분석’ 과제용 앱입니다. 2~6개 아미노산으로 이루어진 펩타이드의 동의 DNA 후보를 전수 탐색하고, 제공된 ClinVar 변이 8건을 분석합니다. 분석 입력은 로컬 파일과 화면 입력뿐입니다.

공유용 웹사이트 코드는 [website 폴더](../website/)에 있어요. [게시된 코돈 탐구실](https://codon-lab-study.baze.cloud)은 설치 없이 열 수 있어요.

## 실행 환경 및 실행 방법

- Python **3.12**, Biopython **1.88**, Matplotlib **3.10.8**, Streamlit **1.50.0**
- 과제 코드가 직접 가져오는 표준 라이브러리는 `csv`, `itertools`뿐입니다. pandas와 NumPy를 직접 가져오거나 계산에 사용하지 않습니다. Matplotlib과 Streamlit 등을 설치하면 각 패키지의 필수 의존성은 함께 설치됩니다.
- 아래 명령은 `python-assignment/` 폴더에서 실행합니다. 이미 활성화한 Python 3.12 환경이 있다면 가상 환경 만들기와 활성화는 생략할 수 있습니다.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
streamlit run app.py
```

Windows PowerShell에서는 `py -3.12 -m venv .venv`와 `.venv\Scripts\Activate.ps1`로 환경을 만들고 활성화합니다.

화면 없이 계산하거나 검증하려면:

```sh
python scripts/run_all.py
python -m tests.test_all
```

`scripts/src`는 Python이 직접 실행한 CLI에서도 동일한 `src/`를 읽게 하는 상대 심볼릭 링크입니다. Windows 등 링크를 지원하지 않는 환경에서는 `python -m scripts.run_all`로 같은 CLI를 실행합니다. 테스트는 `assert`를 사용하므로 `python -O`는 사용하지 않습니다.

## 사용 방법과 결과 해석

1. 펩타이드 기본값은 `MAGRL`입니다. 입력한 뒤 Enter를 누르거나 입력창을 벗어나면 별도의 실행 버튼 없이 계산합니다. 오류 위치는 앞뒤 공백을 제외한 문자열 기준으로 1부터 셉니다. 조합이 10,000개를 넘으면 전수 탐색하지 않습니다.
2. 후보마다 가능한 모든 단일 치환을 번역합니다. `*`가 생기면 넌센스, 번역이 기존과 같으면 동의, 그 외는 미스센스입니다. 넌센스 건수순으로 정렬하고, 동률 안에서는 DNA 사전순 첫 후보를 추천합니다. 순위는 이 정렬 순서이고, 동률 개수에는 추천 서열도 포함됩니다. 슬라이더는 화면 행 수만 바꾸며 CSV에는 전체 후보가 들어갑니다.
3. ClinVar의 `yes`는 위험도 0인 동의 코돈이 있다는 뜻입니다. `safer_codon_examples`는 원래 코돈보다 위험이 낮은 코돈들이며, 해당 코돈이 없으면 비어 있습니다. 행을 선택하면 기록된 염기 치환 하나에 대한 결과도 볼 수 있습니다. 같은 치환을 적용해도 종결되지 않는 경우와 출발 염기 자체가 달라 치환이 성립하지 않는 경우를 나눠 표시합니다.
4. 유효한 입력을 분석할 때마다 화면과 파일을 함께 갱신합니다. 잘못된 입력은 화면에서 이전 결과를 숨기며, 마지막으로 성공한 파일은 덮어쓰지 않습니다. 기본 `MAGRL` 결과와 함께 제공되는 `results/`는 버전 관리 대상입니다. 앱과 CLI를 동시에 실행하면 같은 파일을 덮어쓰므로 하나씩 실행합니다.

## 모듈과 파일 입출력

| 모듈 | 읽거나 사용하는 것 | 만드는 것 |
|---|---|---|
| `app.py` | `data/target_peptide.txt`의 기본값과 화면 입력 | 화면·CSV 다운로드 제공, 공용 함수에 결과 저장 요청 |
| `src/codon_tools.py` | `data/target_peptide.txt`, `Bio.Data.CodonTable`의 표준 DNA 표(id=1) | 입력 검증 결과 및 센스 코돈 61개의 위험도. 호출자가 지정한 CSV나 다운로드 데이터를 작성 |
| `src/design_robust.py` | 정규화된 펩타이드와 표준표. 번역은 `Bio.Seq.Seq.translate` 사용 | 전수 탐색 표, 추천과 동률 수, 각 위치의 최소 위험도 합과 일치 검사 |
| `src/check_clinvar.py` | `data/clinvar_nonsense.csv`의 제공된 8건 | 변이별 위험도, 해당 치환의 가정적 결과와 회피 가능 여부 |
| `src/plot_results.py` | 전체 후보 및 변이 결과 | `results/nonsense_distribution.png`, `results/clinvar_avoidability.png`와 표시용 `Figure` 두 개 |
| `src/run_analysis.py` | 위 모듈의 결과 | `results/codon_risk.csv`, `results/design_summary.csv`, `results/clinvar_check.csv`와 PNG 두 개를 저장하도록 조정 |
| `scripts/run_all.py` | `data/target_peptide.txt`, `data/clinvar_nonsense.csv` (공용 함수 사용) | 결과 파일 5개와 콘솔 요약 |
| `tests/test_all.py` | 로컬 입력과 생성한 결과 파일 | 기본 입력을 다시 계산해 `results/`를 갱신하고, 12개 요구 사항과 파일 형식을 검증 |

## 검증 및 AI 사용 기록

- [AI 사용 기록](docs/ai_log.md): 주제 변경, 도구 분담, 설계 판단, 검증 결과를 정리했습니다.
- [손 계산 검증 기록](docs/hand_check.md): 두 서열의 코돈별 손 계산과 프로그램 출력 비교를 정리했습니다.

## 가정과 한계

모든 단일 치환 확률이 같다고 가정했습니다. 가능한 사건을 같은 가중치로 세며, 코돈 위험도는 9가지 단일 치환 중 종결코돈이 되는 사건 수입니다. 실제 염기 치환 빈도는 위치, 주변 서열 및 치환 유형에 따라 다를 수 있습니다. 복수 염기 변이, 코돈 사용 편향, 발현, 스플라이싱과 조기 종결 이후의 세포 반응은 이 모델에 포함하지 않습니다. 따라서 위험도 0은 이 가정에서 단일 염기 치환으로 종결코돈이 생기지 않는다는 뜻이지, 실제 변이 위험이 0이라는 뜻은 아닙니다.

이 분석은 병원성을 예측하지 않습니다. 이미 공개된 분류를 입력으로 받아, 같은 아미노산에 다른 동의 코돈을 썼다면 어떤 단일 치환에서 조기 종결을 피할 수 있었는지라는 가정적 질문만 계산합니다. 제공된 변이 기록은 수정하거나 추가하지 않았으며, 다른 환자나 질환에 일반화할 수 없습니다.
