"""실제로 보고된 넌센스 변이를 읽어, 코돈 선택으로 피할 수 있었는지 따진다.

입력은 `data/clinvar_nonsense.csv`다. 과제에서 제공된 8건에 더해, ClinVar의
변이 기록에서 확인한 12건을 같은 형식으로 보탰다. 보탠 행마다 원래 코돈을
무엇을 근거로 적었는지 `codon_evidence` 칸에 남겼다. 값을 지어내지 않고,
코드가 번역·단일 치환·종결 여부를 전부 검사해 어긋나면 그 자리에서 멈춘다.
"""

import csv

from Bio.Seq import Seq

from .codon_tools import TABLE, codon_risk_rows
from .mutation_model import WEIGHTS, nonsense_events, substitution_class, weighted_nonsense_risk


CLINVAR_INPUT = 'data/clinvar_nonsense.csv'
CLINVAR_PATH = 'results/clinvar_check.csv'
SPECTRUM_PATH = 'results/clinvar_spectrum.csv'
CLINVAR_FIELDS = ('gene', 'hgvs_c', 'protein_change', 'original_codon', 'new_codon',
                  'amino_acid', 'substitution_class', 'substitution_weight',
                  'original_codon_risk', 'original_weighted_risk',
                  'min_risk_among_synonymous', 'min_weighted_among_synonymous',
                  'safer_codon_examples', 'avoidable_by_codon_choice',
                  'condition', 'source', 'codon_evidence')
SPECTRUM_SUMMARY_FIELDS = ('substitution', 'amino_acid', 'substitution_class', 'weight',
                           'observed_variants', 'observed_share')


def variant_details(record):
    original, new = record['original_codon'], record['new_codon']
    amino_acid = str(Seq(original).translate(table=TABLE.id))
    differences = [index for index, pair in enumerate(zip(original, new)) if pair[0] != pair[1]]
    if (len(new) != 3 or str(Seq(new).translate(table=TABLE.id)) != '*'
            or len(differences) != 1 or amino_acid != record['amino_acid']):
        raise ValueError(f"입력 변이의 단일 치환 또는 번역이 맞지 않습니다: {record['hgvs_c']}")

    site = differences[0]
    old_base, new_base = original[site], new[site]
    kind = substitution_class(original, site, new_base)
    risk_rows = codon_risk_rows(amino_acid)

    no_stop_after = []
    event_not_applicable = []
    for row in risk_rows:
        codon = row['codon']
        if codon[site] != old_base:
            event_not_applicable.append(codon)
        elif str(Seq(codon[:site] + new_base + codon[site + 1:]).translate(table=TABLE.id)) != '*':
            no_stop_after.append(codon)

    original_risk = row_value(risk_rows, original, 'nonsense_risk')
    original_weighted = weighted_nonsense_risk(original)
    min_risk = min(row['nonsense_risk'] for row in risk_rows)
    min_weighted = min(row['weighted_nonsense_risk'] for row in risk_rows)
    summary = {field: record[field] for field in
               ('gene', 'hgvs_c', 'protein_change', 'original_codon', 'new_codon',
                'condition', 'source', 'codon_evidence')}
    summary.update(amino_acid=amino_acid, substitution_class=kind,
                   substitution_weight=WEIGHTS[kind],
                   original_codon_risk=original_risk,
                   original_weighted_risk=original_weighted,
                   min_risk_among_synonymous=min_risk,
                   min_weighted_among_synonymous=min_weighted,
                   safer_codon_examples='; '.join(row['codon'] for row in risk_rows
                                                  if row['nonsense_risk'] < original_risk),
                   avoidable_by_codon_choice='yes' if min_risk == 0 else 'no')
    return dict(summary=summary, risk_rows=risk_rows, position=site + 1, old_base=old_base,
                new_base=new_base, new_codon=new, substitution_class=kind,
                events=nonsense_events(original), no_stop_after=no_stop_after,
                event_not_applicable=event_not_applicable)


def row_value(rows, codon, field):
    for row in rows:
        if row['codon'] == codon:
            return row[field]
    raise ValueError(f'표에 없는 코돈입니다: {codon}')


def check_clinvar(path=CLINVAR_INPUT):
    with open(path, encoding='utf-8', newline='') as source:
        return [variant_details(row) for row in csv.DictReader(source)]


def spectrum_summary(variants):
    """모은 변이를 '어떤 코돈이 어떤 종결코돈이 되었는가'로 집계한다.

    이 표본은 무작위 추출이 아니라 직접 고른 변이들이므로, 비율 자체를
    사람 전체의 추정치로 읽으면 안 된다. 가중치 모델이 매긴 순서와
    실제로 보고된 변이가 몰리는 쪽이 같은지를 보는 용도다.
    """
    counts = {}
    for variant in variants:
        summary = variant['summary']
        key = f"{summary['original_codon']}>{summary['new_codon']}"
        entry = counts.setdefault(key, {'substitution': key, 'amino_acid': summary['amino_acid'],
                                        'substitution_class': summary['substitution_class'],
                                        'weight': summary['substitution_weight'],
                                        'observed_variants': 0})
        entry['observed_variants'] += 1
    total = sum(entry['observed_variants'] for entry in counts.values())
    rows = sorted(counts.values(), key=lambda entry: (-entry['observed_variants'],
                                                      entry['substitution']))
    for entry in rows:
        entry['observed_share'] = round(entry['observed_variants'] / total, 3)
    return rows
