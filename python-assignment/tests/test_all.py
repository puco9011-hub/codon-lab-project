"""assert 기반 검증. `python -m tests.test_all`로 실행한다(`python -O`는 쓰지 않는다)."""

import csv
import time
from math import log

from Bio.Seq import Seq

from src.check_clinvar import (CLINVAR_FIELDS, CLINVAR_PATH, SPECTRUM_PATH,
                               SPECTRUM_SUMMARY_FIELDS, check_clinvar)
from src.codon_tools import (AMINO_ACIDS, CODON_FIELDS, CODON_PATH, CODON_USAGE, CODONS_BY_AA,
                             STOP_CODONS, TABLE, codon_risk_rows, load_codon_usage, load_target,
                             nonsense_risk, validate_peptide)
from src.design_robust import (DESIGN_FIELDS, DESIGN_PATH, classify_substitutions, design,
                               exhaustive_design, independent_minimum, nonsense_distribution)
from src.mutation_model import (COMPARISON_PATH, WEIGHTS, model_facts, nonsense_events,
                                spectrum_comparison, substitution_class, weighted_nonsense_risk)
from src.plot_results import AVOIDABILITY_PATH, DISTRIBUTION_PATH, GROWTH_PATH, SPECTRUM_PATH as RISK_PNG
from src.run_analysis import analyze, save_results


def test_all():
    # 1: 코돈별 균등 위험.
    expected_risks = {
        'TTA': 2, 'TTG': 1, 'CTG': 0, 'CTT': 0, 'GGA': 1, 'GGC': 0,
        'CGA': 1, 'AGA': 1, 'CGT': 0, 'AGG': 0, 'TCA': 2, 'TCG': 1,
        'TCT': 0, 'TGG': 2, 'CAA': 1, 'CAG': 1, 'TAT': 2, 'TAC': 2,
    }
    for codon, expected in expected_risks.items():
        assert nonsense_risk(codon) == expected, codon
    assert len(codon_risk_rows()) == 61
    assert {aa for aa in AMINO_ACIDS if all(row['nonsense_risk'] > 0 for row in codon_risk_rows(aa))} == {
        'W', 'Q', 'K', 'E', 'Y', 'C',
    }

    # 2: 사람 코돈 사용 빈도 파일. 아미노산마다 합이 1에 가까워야 한다.
    assert len(load_codon_usage()) == 61
    for aa, codons in CODONS_BY_AA.items():
        assert abs(sum(CODON_USAGE[codon] for codon in codons) - 1.0) <= 0.05, aa
    assert CODON_USAGE['TGG'] == 1.0
    assert max(CODONS_BY_AA['L'], key=lambda codon: CODON_USAGE[codon]) == 'CTG'

    # 3: 가중치 등급 분류. CpG는 C 뒤가 G일 때, G 앞이 C일 때만이다.
    assert substitution_class('CGA', 0, 'T') == 'cpg_transition'
    assert substitution_class('CAG', 0, 'T') == 'transition'
    assert substitution_class('GGA', 0, 'T') == 'transversion'
    assert substitution_class('TGG', 2, 'A') == 'transition'
    assert WEIGHTS['cpg_transition'] > WEIGHTS['transition'] > WEIGHTS['transversion']
    assert weighted_nonsense_risk('CGA') == WEIGHTS['cpg_transition']
    assert weighted_nonsense_risk('GGA') == WEIGHTS['transversion']
    assert weighted_nonsense_risk('TGG') == 2 * WEIGHTS['transition']

    # 4: 유전암호표에서 직접 센 구조적 사실.
    facts = model_facts()
    assert facts['sense_codons_reaching_stop'] == 18
    assert facts['distinct_substitutions'] == 23
    assert facts['class_counts']['cpg_transition'] == 1
    assert facts['highest_weighted_codon'] == 'CGA'
    assert sum(facts['stop_codon_counts'].values()) == 23

    # 5: 종결을 만드는 치환의 CpG 여부는 항상 그 코돈 안에서 정해진다.
    #    (그래서 가중치를 넣어도 자리별 독립성이 깨지지 않는다.)
    needs_outside = 0
    for codon in TABLE.forward_table:
        for site in range(3):
            for base in 'ACGT':
                if base == codon[site] or codon[:site] + base + codon[site + 1:] not in STOP_CODONS:
                    continue
                if (codon[site], base) == ('C', 'T') and site == 2:
                    needs_outside += 1
                if (codon[site], base) == ('G', 'A') and site == 0:
                    needs_outside += 1
    assert needs_outside == 0

    # 6: 기본 입력의 후보 수, 분포, 최솟값, 동률.
    assert load_target() == 'MAGRL'
    report = analyze('MAGRL')
    assert report['combinations'] == 576
    assert report['distribution'] == {0: 192, 1: 208, 2: 120, 3: 48, 4: 8}
    assert sum(report['distribution'].values()) == 576
    assert report['minimum_nonsense'] == 0 == independent_minimum('MAGRL')
    assert report['tie_count'] == 192
    assert report['minimum_weighted'] == 0

    # 7: 코돈 사용 빈도를 2순위 기준으로 넣으면 192개 동률이 하나로 좁혀진다.
    assert report['tie_count_with_usage'] == 1
    assert report['recommended_sequence'] == 'ATGGCCGGCAGGCTG'
    assert report['rows'][0]['dna_sequence'] == report['recommended_sequence']
    assert report['rows'][0]['nonsense_count'] == 0

    # 8: 상위 목록의 모든 값이, 서열을 직접 번역한 결과와 같아야 한다.
    for row in report['rows']:
        direct = classify_substitutions(row['dna_sequence'])
        for field in ('synonymous_count', 'missense_count', 'nonsense_count', 'total_substitutions'):
            assert row[field] == direct[field], (row['dna_sequence'], field)
        assert str(Seq(row['dna_sequence']).translate(table=1)) == 'MAGRL'
        assert sum(weighted_nonsense_risk(row['dna_sequence'][i:i + 3])
                   for i in range(0, 15, 3)) == row['weighted_nonsense_risk']

    # 9: 전수 탐색과 비교. 순위 없이 집합과 분포가 같아야 한다.
    everything = exhaustive_design('MAGRL')
    assert len(everything['rows']) == 576
    assert everything['minimum_nonsense'] == report['minimum_nonsense']
    assert everything['tie_count'] == report['tie_count']
    frequencies = {}
    for row in everything['rows']:
        frequencies[row['nonsense_count']] = frequencies.get(row['nonsense_count'], 0) + 1
    assert frequencies == report['distribution']
    assert nonsense_distribution('WY') == {4: 2}
    assert design('WY')['minimum_nonsense'] == independent_minimum('WY') == 4

    # 10: 손 계산으로 확인한 두 서열.
    for dna, expected in [('ATGGCTGGTCGTCTG', (13, 32, 0)), ('ATGGCTGGACGATTA', (12, 29, 4))]:
        row = classify_substitutions(dna)
        for field, count in zip(('synonymous_count', 'missense_count', 'nonsense_count'), expected):
            assert row[field] == count, (dna, field)

    # 11: 입력 검증. 오류 상태와 최초 오류 위치.
    for text, status, position in [
        ('', 'empty_input', 1), ('MAGRX', 'invalid_amino_acid', 5),
        ('MAG*L', 'stop_symbol_not_allowed', 4), (' magrl ', 'ok', None),
        ('M', 'peptide_too_short', 2), ('A' * 2001, 'peptide_too_long', 2001),
    ]:
        result = validate_peptide(text)
        assert result['status'] == status and result['position'] == position, text
    assert validate_peptide(' magrl ')['peptide'] == 'MAGRL'
    assert validate_peptide('M?*')['position'] == 2

    # 12: 길이 제한 해제. 전수 탐색이 불가능한 길이도 즉시 끝나야 한다.
    long_peptide = 'MLRSAGPTVLRSAGPTVLRSAGPTV' * 8
    started = time.perf_counter()
    big = design(long_peptide, top=5)
    elapsed = time.perf_counter() - started
    assert big['status'] == 'ok' and len(big['peptide']) == 200
    assert big['combinations'] > 10 ** 100
    assert len(str(big['tie_count'])) > 50
    assert big['minimum_nonsense'] == independent_minimum(long_peptide)
    assert sum(big['distribution'].values()) == big['combinations']
    assert len(big['rows']) == 5 and elapsed < 5.0, elapsed
    best = big['rows'][0]
    assert best['nonsense_count'] == big['minimum_nonsense']
    assert str(Seq(best['dna_sequence']).translate(table=1)) == long_peptide

    # 13: 중간 길이에서 상위 목록이 전수 탐색의 상위와 정확히 같은 순서여야 한다.
    medium = 'LRSAG'
    picked = design(medium, top=25)['rows']

    def codons_of(dna):
        return [dna[index:index + 3] for index in range(0, len(dna), 3)]

    def ordering(dna):
        parts = codons_of(dna)
        return (sum(weighted_nonsense_risk(codon) for codon in parts),
                -sum(log(CODON_USAGE[codon]) for codon in parts), dna)

    scored = sorted((row['dna_sequence'] for row in exhaustive_design(medium)['rows']), key=ordering)
    assert [row['dna_sequence'] for row in picked] == scored[:25]

    # 14: 보고된 변이. 모든 행이 번역·단일 치환·종결 검사를 통과해야 한다.
    variants = check_clinvar()
    assert len(variants) == 20
    for variant in variants:
        summary = variant['summary']
        assert str(Seq(summary['original_codon']).translate(table=1)) == summary['amino_acid']
        assert summary['new_codon'] in STOP_CODONS
        assert summary['substitution_class'] in WEIGHTS
        assert summary['substitution_weight'] == WEIGHTS[summary['substitution_class']]
        assert summary['codon_evidence']
    labels = [variant['summary']['avoidable_by_codon_choice'] for variant in variants]
    assert labels.count('yes') + labels.count('no') == 20
    arg = [v for v in variants if v['summary']['original_codon'] == 'CGA']
    assert len(arg) == 10 and all(v['substitution_class'] == 'cpg_transition' for v in arg)
    assert variants[3]['no_stop_after'] == ['TCC', 'TCG', 'TCT']
    assert variants[3]['event_not_applicable'] == ['AGC', 'AGT']
    assert variants[4]['no_stop_after'] == variants[4]['event_not_applicable'] == []

    # 15: 발표된 관측 비율과의 비교표.
    #     가중 모델은 어떤 항목에서는 관측에 가까워지고, 어떤 항목에서는 멀어진다.
    #     좋아지는 항목만 검증하면 한계가 코드에서 보이지 않으므로 양쪽을 모두 고정한다.
    comparison = {row['item']: row for row in spectrum_comparison()}

    def closer(item):
        row = comparison[item]
        return (abs(row['weighted_percent'] - row['published_percent'])
                < abs(row['uniform_percent'] - row['published_percent']))

    for item in ('TAA', 'CGA>TGA'):          # 가까워지는 쪽
        assert closer(item), item
    for item in ('TGA', 'TAG'):              # 멀어지는 쪽 (코돈 빈도를 넣지 않은 한계)
        assert not closer(item), item
    assert comparison['CGA>TGA']['uniform_percent'] < comparison['CGA>TGA']['weighted_percent']
    assert comparison['CAG>TAG']['weighted_percent'] < comparison['CAG>TAG']['published_percent']

    # 16: 후보 수는 펩타이드에 따라 달라진다. '200자 = 몇 개'라고 말할 수 없다.
    assert validate_peptide('M' * 200)['combinations'] == 1
    assert validate_peptide('L' * 200)['combinations'] == 6 ** 200
    assert validate_peptide('MLRSAGPTVLRSAGPTVLRSAGPTV' * 8)['combinations'] == big['combinations']

    # 17: 실제로 만든 결과 파일을 다시 읽어 행 수와 머리글을 확인.
    save_results(report)
    for path, fields, length in [(CODON_PATH, CODON_FIELDS, 61),
                                 (DESIGN_PATH, DESIGN_FIELDS, len(report['rows'])),
                                 (CLINVAR_PATH, CLINVAR_FIELDS, 20),
                                 (SPECTRUM_PATH, SPECTRUM_SUMMARY_FIELDS, len(report['spectrum_rows']))]:
        with open(path, encoding='utf-8', newline='') as source:
            reader = csv.DictReader(source)
            assert tuple(reader.fieldnames) == fields, path
            assert len(list(reader)) == length, path
    with open(COMPARISON_PATH, encoding='utf-8', newline='') as source:
        assert len(list(csv.DictReader(source))) == 5
    for path in (DISTRIBUTION_PATH, AVOIDABILITY_PATH, RISK_PNG, GROWTH_PATH):
        with open(path, 'rb') as picture:
            assert picture.read(8) == b'\x89PNG\r\n\x1a\n', path

    # 18: 종결코돈을 만들 수 없는 코돈은 가중 위험도 0이어야 한다.
    for codon in TABLE.forward_table:
        assert (weighted_nonsense_risk(codon) == 0) == (nonsense_risk(codon) == 0), codon
        assert len(nonsense_events(codon)) == nonsense_risk(codon), codon


if __name__ == '__main__':
    test_all()
    print('요구된 검증 18개와 출력 파일 확인을 통과했습니다.')
