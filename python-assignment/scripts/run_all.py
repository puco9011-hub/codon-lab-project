from src.codon_tools import load_target
from src.run_analysis import analyze, save_results


def main():
    report = analyze(load_target())
    if report['status'] != 'ok':
        raise SystemExit(report)
    save_results(report)
    print(f"추천: {report['recommended_sequence']} | 위험도 최솟값: {report['minimum_nonsense']} | "
          f"최소 위험도 달성: {report['tie_count']}개 | 전체: {report['combinations']}개")
    print('results/에 CSV 3개와 PNG 2개를 저장했습니다.')


if __name__ == '__main__':
    main()
