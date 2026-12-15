# 코돈 탐구실 — 공유용 웹사이트

- [공개 사이트](https://codon-lab-study.baze.cloud)
- [과제용 Python 앱과 결과 파일](../python-assignment/README.md)

이 웹사이트는 입력을 브라우저 밖으로 보내거나 저장하지 않아요. CSV와 PNG로 결과를 내려받을 수
있어요. 기존 Python 과제의 실행 방법과 출력 파일은 바뀌지 않았어요.

웹사이트는 유전암호표를 다시 구현하지 않아요. Python 쪽에서 Biopython으로 계산한 값을
`src/codon/reference.json`으로 내보내고, 웹사이트는 그 값을 자리별로 더하기만 해요.
상위 후보를 꺼내는 방식과 분포·동률 수를 세는 방식도 Python과 같아요. 후보 수와 동률 수는
200자에서 150자리를 넘기 때문에 `BigInt`로 셉니다.

## 로컬 실행

Node.js 24를 사용해요. 이 폴더에서 실행해 주세요.

```sh
npm ci
npm run dev
npm run build
```

## 참조 데이터 다시 만들기

Python 과제 환경을 설치한 뒤 `python-assignment/` 폴더에서 실행해 주세요. 이 스크립트는 기존
Python 모듈을 호출해 코돈별 치환 건수·가중 위험·사람 코돈 사용 빈도, 보고된 변이 분석,
모델-관측 비교표를 내보내요.

```sh
PYTHONPATH=. python ../website/scripts/export-codon-reference.py > ../website/src/codon/reference.json
```
