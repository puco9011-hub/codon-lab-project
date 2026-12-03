# 코돈 탐구실 — 공유용 웹사이트

- [공개 사이트](https://codon-lab-study.baze.cloud)
- [과제용 Python 앱과 결과 파일](../python-assignment/README.md)

이 웹사이트는 입력을 브라우저 밖으로 보내거나 저장하지 않아요. CSV와 PNG로 결과를 내려받을 수 있어요. 기존 Python 과제의 실행 방법과 출력 파일은 바뀌지 않았어요.

## 로컬 실행

Node.js 24를 사용해요. 이 폴더에서 실행해 주세요.

```sh
npm ci
npm run dev
npm run build
```

## 참조 데이터 다시 만들기

Python 과제 환경을 설치한 뒤 `python-assignment/` 폴더에서 실행해 주세요. 이 스크립트는 기존 Python 모듈을 호출해 표준 코돈별 치환 건수와 제공된 ClinVar 변이 분석을 내보내요.

```sh
PYTHONPATH=. python ../website/scripts/export-codon-reference.py > ../website/src/codon/reference.json
```
