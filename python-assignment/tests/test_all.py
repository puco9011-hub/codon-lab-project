import csv

from Bio.Seq import Seq

from src.check_clinvar import CLINVAR_FIELDS, CLINVAR_PATH, check_clinvar
from src.codon_tools import AMINO_ACIDS, CODON_FIELDS, CODON_PATH, codon_risk_rows, load_target, nonsense_risk, validate_peptide
from src.design_robust import DESIGN_FIELDS, DESIGN_PATH, classify_substitutions, exhaustive_design, independent_minimum
from src.plot_results import AVOIDABILITY_PATH, DISTRIBUTION_PATH
from src.run_analysis import analyze, save_results


def test_all():
    expected_risks = {
        'TTA': 2, 'TTG': 1, 'CTG': 0, 'CTT': 0, 'GGA': 1, 'GGC': 0,
        'CGA': 1, 'AGA': 1, 'CGT': 0, 'AGG': 0, 'TCA': 2, 'TCG': 1,
        'TCT': 0, 'TGG': 2, 'CAA': 1, 'CAG': 1, 'TAT': 2, 'TAC': 2,
    }
    # 1–2: 코돈별 위험과 위험도 0인 동의 코돈이 없는 아미노산.
    for codon, expected in expected_risks.items():
        assert nonsense_risk(codon) == expected, codon
    assert len(codon_risk_rows()) == 61
    assert {aa for aa in AMINO_ACIDS if all(row['nonsense_risk'] > 0 for row in codon_risk_rows(aa))} == {
        'W', 'Q', 'K', 'E', 'Y', 'C',
    }

    # 3–6: 후보 수, 치환의 분할, 최솟값·최댓값과 동률 수.
    assert load_target() == 'MAGRL'
    report = analyze('MAGRL')
    rows = report['rows']
    assert report['combinations'] == len(rows) == len({row['dna_sequence'] for row in rows}) == 576
    for row in rows:
        assert row['total_substitutions'] == 45
        assert row['synonymous_count'] + row['missense_count'] + row['nonsense_count'] == 45
        assert Seq(row['dna_sequence']).translate(table=1) == 'MAGRL'
    counts = [row['nonsense_count'] for row in rows]
    assert counts == sorted(counts)
    assert min(counts) == report['minimum_nonsense'] == 0
    assert counts.count(0) == report['tie_count'] == 192
    assert max(counts) == 4 and counts.count(4) == 8
    assert report['recommended_sequence'] == rows[0]['dna_sequence']

    # 7–8: 지정 서열의 모든 분류를 확인.
    by_dna = {row['dna_sequence']: row for row in rows}
    for dna, expected in [('ATGGCTGGTCGTCTG', (13, 32, 0)), ('ATGGCTGGACGATTA', (12, 29, 4))]:
        row = classify_substitutions(dna)
        for field, count in zip(('synonymous_count', 'missense_count', 'nonsense_count'), expected):
            assert row[field] == by_dna[dna][field] == count, (dna, field)

    # 9: 독립적으로 고른 코돈별 최소 위험도의 합과 비교.
    assert report['minimum_nonsense'] == independent_minimum('MAGRL')
    assert exhaustive_design('WY')['minimum_nonsense'] == independent_minimum('WY') == 4

    # 10–11: 오류 상태, 최초 오류 위치, 정규화와 탐색 중단.
    for text, status, position in [
        ('', 'empty_input', 1), ('MAGRX', 'invalid_amino_acid', 5),
        ('MAG*L', 'stop_symbol_not_allowed', 4), (' magrl ', 'ok', None),
        ('M', 'peptide_too_short', 2), ('MAGRLKK', 'peptide_too_long', 7),
    ]:
        result = validate_peptide(text)
        assert result['status'] == status and result['position'] == position, text
    assert validate_peptide(' magrl ')['peptide'] == 'MAGRL'
    assert validate_peptide('M?*')['position'] == 2
    oversized = exhaustive_design('LLLLLL')
    assert oversized['status'] == 'too_many_combinations'
    assert oversized['combinations'] == 46656 and 'rows' not in oversized

    # 12: 실제 생성한 CSV를 다시 읽어 행 수와 판정을 확인.
    save_results(report)
    for path, fields, length in [(CODON_PATH, CODON_FIELDS, 61), (DESIGN_PATH, DESIGN_FIELDS, 576),
                                 (CLINVAR_PATH, CLINVAR_FIELDS, 8)]:
        with open(path, encoding='utf-8', newline='') as source:
            reader = csv.DictReader(source)
            assert tuple(reader.fieldnames) == fields
            records = list(reader)
            assert len(records) == length
        if path == CLINVAR_PATH:
            labels = [row['avoidable_by_codon_choice'] for row in records]
            assert labels.count('yes') == 4 and labels.count('no') == 4
    for path in (DISTRIBUTION_PATH, AVOIDABILITY_PATH):
        with open(path, 'rb') as picture:
            assert picture.read(8) == b'\x89PNG\r\n\x1a\n'

    variants = check_clinvar()
    assert variants[3]['no_stop_after'] == ['TCC', 'TCG', 'TCT']
    assert variants[3]['event_not_applicable'] == ['AGC', 'AGT']
    assert variants[4]['no_stop_after'] == variants[4]['event_not_applicable'] == []


if __name__ == '__main__':
    test_all()
    print('요구된 테스트 12개와 출력 파일 검증을 통과했습니다.')
