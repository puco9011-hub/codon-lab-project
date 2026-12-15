from src.codon_tools import load_target
from src.design_robust import DEFAULT_TOP
from src.run_analysis import analyze, save_results


def main():
    report = analyze(load_target(), DEFAULT_TOP)
    if report['status'] != 'ok':
        raise SystemExit(report)
    save_results(report)
    facts = report['facts']
    combinations = report['combinations']
    shown = f'{combinations:,}' if combinations < 10 ** 12 else f'{combinations:.3e}'
    print(f"펩타이드: {report['peptide']} | 전체 후보: {shown}개")
    print(f"추천: {report['recommended_sequence']} | 넌센스 최솟값: {report['minimum_nonsense']} | "
          f"가중 위험 최솟값: {report['minimum_weighted']} | "
          f"코돈 사용 점수: {report['recommended_usage_score']}")
    print(f"최소 위험 동률: {report['tie_count']}개 | "
          f"사용 빈도까지 같은 서열: {report['tie_count_with_usage']}개")
    print(f"종결이 될 수 있는 센스 코돈 {facts['sense_codons_reaching_stop']}개 · "
          f"종결을 만드는 치환 {facts['distinct_substitutions']}가지 · "
          f"그중 CpG 전이 {facts['class_counts'].get('cpg_transition', 0)}가지 "
          f"(가중 위험 1위 {facts['highest_weighted_codon']})")
    for row in report['comparison_rows']:
        print(f"  {row['item']:<8} 균등 {row['uniform_percent']:>5}% | "
              f"가중 {row['weighted_percent']:>5}% | 발표 {row['published_percent']:>5}%")
    print(f"보고된 변이 {len(report['variants'])}건을 분석했습니다.")
    print('results/에 CSV 4개와 PNG 4개를 저장했습니다.')


if __name__ == '__main__':
    main()
