"""같은 펩타이드를 만드는 DNA 후보 중 조기 종결 위험이 가장 낮은 서열 찾기.

3차 발표까지는 후보를 전부 만들어 비교했다. 그 방식은 아미노산이 한 개 늘 때마다
후보 수가 최대 6배로 늘어서 금방 못 쓰게 된다(류신 10개면 6^10 = 6천만 개).

단일 염기 치환은 그 염기가 속한 코돈 하나만 바꾼다. 그래서 서열 전체의 위험은
자리마다의 위험을 더한 값이고, 자리끼리 서로 영향을 주지 않는다. 이 성질을 쓰면
후보를 만들지 않고도 최솟값, 동률 개수, 분포 전체를 바로 계산할 수 있다.

CpG 가중치를 넣어도 이 성질이 깨지지 않는다는 점은 `tests/test_all.py`에서
유전암호표를 직접 세어 확인한다(종결코돈을 만드는 치환 23가지 중, CpG 여부가
코돈 바깥 염기에 달린 것은 0가지).
"""

import heapq
from itertools import product
from math import exp, log

from Bio.Seq import Seq

from .codon_tools import (CODON_USAGE, CODONS_BY_AA, EXHAUSTIVE_LIMIT, TABLE,
                          nonsense_risk, single_substitutions, validate_peptide)
from .mutation_model import weighted_nonsense_risk


DESIGN_PATH = 'results/design_summary.csv'
DESIGN_FIELDS = ('rank', 'dna_sequence', 'synonymous_count', 'missense_count',
                 'nonsense_count', 'weighted_nonsense_risk', 'codon_usage_score',
                 'total_substitutions')
DEFAULT_TOP = 20


def codon_profile(codon):
    """코돈 하나의 단일 치환 9가지를 동의·미스센스·넌센스로 나눈다."""
    original = TABLE.forward_table[codon]
    synonymous = missense = nonsense = 0
    for mutant in single_substitutions(codon):
        translated = str(Seq(mutant).translate(table=TABLE.id))
        if translated == '*':
            nonsense += 1
        elif translated == original:
            synonymous += 1
        else:
            missense += 1
    return {'synonymous': synonymous, 'missense': missense, 'nonsense': nonsense}


PROFILES = {codon: codon_profile(codon) for codon in sorted(TABLE.forward_table)}


def classify_substitutions(dna):
    """서열 전체를 직접 번역해 분류한다. 자리별 합산 결과를 검증할 때 쓴다."""
    original = Seq(dna).translate(table=TABLE.id)
    synonymous = missense = nonsense = 0
    for mutant in single_substitutions(dna):
        translated = Seq(mutant).translate(table=TABLE.id)
        if '*' in translated:
            nonsense += 1
        elif translated == original:
            synonymous += 1
        else:
            missense += 1
    return dict(dna_sequence=dna, synonymous_count=synonymous,
                missense_count=missense, nonsense_count=nonsense,
                total_substitutions=synonymous + missense + nonsense)


def independent_minimum(peptide):
    return sum(min(nonsense_risk(codon) for codon in CODONS_BY_AA[aa]) for aa in peptide)


def position_options(peptide):
    """자리마다 쓸 수 있는 코돈과 그 코돈의 지표를 모은다.

    정렬 기준은 (가중 위험 오름차순, 코돈 사용 빈도 내림차순, 코돈 사전순)이다.
    두 기준을 하나의 점수로 합칠 때, 가중 위험 1의 차이가 사용 빈도의 어떤 차이보다
    항상 크도록 배율(scale)을 잡는다. 그래야 '위험이 먼저, 사용 빈도는 그 다음'이라는
    순서가 점수 비교만으로 그대로 지켜진다.
    """
    penalties = [-log(CODON_USAGE[codon]) for codon in TABLE.forward_table]
    scale = len(peptide) * max(penalties) + 1.0

    options = []
    for aa in peptide:
        entries = []
        for codon in CODONS_BY_AA[aa]:
            profile = PROFILES[codon]
            penalty = -log(CODON_USAGE[codon])
            entries.append({'codon': codon, 'nonsense': profile['nonsense'],
                            'synonymous': profile['synonymous'], 'missense': profile['missense'],
                            'weighted': weighted_nonsense_risk(codon),
                            'usage': CODON_USAGE[codon], 'penalty': penalty,
                            'cost': weighted_nonsense_risk(codon) * scale + penalty})
        entries.sort(key=lambda entry: (entry['cost'], entry['codon']))
        options.append(entries)
    return options


def nonsense_distribution(peptide):
    """넌센스 치환 수별 후보 서열 개수. 후보를 만들지 않고 자리별로 합성곱한다."""
    distribution = {0: 1}
    for aa in peptide:
        step = {}
        counts = {}
        for codon in CODONS_BY_AA[aa]:
            value = PROFILES[codon]['nonsense']
            counts[value] = counts.get(value, 0) + 1
        for carried, ways in distribution.items():
            for value, repeats in counts.items():
                step[carried + value] = step.get(carried + value, 0) + ways * repeats
        distribution = step
    return dict(sorted(distribution.items()))


def tie_counts(peptide, options):
    """최적값을 달성하는 서열이 몇 개인지. 자리마다의 개수를 곱하면 된다."""
    combined = 1
    for entries in options:
        best = entries[0]['cost']
        combined *= sum(abs(entry['cost'] - best) < 1e-9 for entry in entries)
    plain = 1
    for aa in peptide:
        values = [PROFILES[codon]['nonsense'] for codon in CODONS_BY_AA[aa]]
        plain *= values.count(min(values))
    return combined, plain


def best_sequences(options, limit):
    """점수가 낮은 순서대로 서열을 limit개만 만든다.

    자리마다 코돈을 점수순으로 정렬해 두면, 전체 점수가 작은 조합은
    '가장 좋은 조합에서 한 자리씩 한 칸 물러난 것'들 사이에만 있다.
    그래서 후보 전체를 만들지 않고도 상위 limit개를 순서대로 뽑을 수 있다.
    """
    start = (0,) * len(options)
    base = sum(entries[0]['cost'] for entries in options)
    heap = [(base, start)]
    seen = {start}
    picked = []
    while heap and len(picked) < limit:
        cost, indices = heapq.heappop(heap)
        picked.append((cost, indices))
        for position, index in enumerate(indices):
            if index + 1 >= len(options[position]):
                continue
            nxt = indices[:position] + (index + 1,) + indices[position + 1:]
            if nxt in seen:
                continue
            seen.add(nxt)
            step = options[position][index + 1]['cost'] - options[position][index]['cost']
            heapq.heappush(heap, (cost + step, nxt))
    return picked


def summarize(options, indices):
    chosen = [options[position][index] for position, index in enumerate(indices)]
    length = len(chosen)
    return {'dna_sequence': ''.join(entry['codon'] for entry in chosen),
            'synonymous_count': sum(entry['synonymous'] for entry in chosen),
            'missense_count': sum(entry['missense'] for entry in chosen),
            'nonsense_count': sum(entry['nonsense'] for entry in chosen),
            'weighted_nonsense_risk': sum(entry['weighted'] for entry in chosen),
            'codon_usage_score': round(exp(sum(log(entry['usage']) for entry in chosen) / length), 4),
            'total_substitutions': length * 9}


def design(text, top=DEFAULT_TOP):
    """메인 진입점. 후보를 전부 만들지 않고 최적값·동률·분포·상위 목록을 낸다."""
    validation = validate_peptide(text)
    if validation['status'] != 'ok':
        return validation

    peptide = validation['peptide']
    options = position_options(peptide)
    picked = best_sequences(options, max(1, top))
    rows = [dict(summarize(options, indices), _cost=cost) for cost, indices in picked]
    rows.sort(key=lambda row: (row['_cost'], row['dna_sequence']))
    for rank, row in enumerate(rows, 1):
        row['rank'] = rank
    for row in rows:
        del row['_cost']

    distribution = nonsense_distribution(peptide)
    minimum = min(distribution)
    if minimum != independent_minimum(peptide):
        raise ValueError('분포의 최솟값이 코돈별 최소 위험도 합과 일치하지 않습니다.')
    tie_combined, tie_plain = tie_counts(peptide, options)
    if tie_plain != distribution[minimum]:
        raise ValueError('최소 위험 동률 수가 분포 계산과 일치하지 않습니다.')

    best = rows[0]
    return dict(validation, rows=rows, distribution=distribution,
                recommended_sequence=best['dna_sequence'],
                recommended_usage_score=best['codon_usage_score'],
                minimum_nonsense=minimum,
                minimum_weighted=best['weighted_nonsense_risk'],
                tie_count=tie_plain, tie_count_with_usage=tie_combined,
                shown_rows=len(rows))


def exhaustive_design(text):
    """후보를 전부 만들어 비교하는 3차 발표까지의 방식. 지금은 검증용으로만 쓴다."""
    validation = validate_peptide(text)
    if validation['status'] != 'ok':
        return validation
    if validation['combinations'] > EXHAUSTIVE_LIMIT:
        return dict(validation, status='too_many_combinations')

    peptide = validation['peptide']
    rows = [classify_substitutions(''.join(codons))
            for codons in product(*(CODONS_BY_AA[aa] for aa in peptide))]
    rows.sort(key=lambda row: (row['nonsense_count'], row['dna_sequence']))
    minimum = rows[0]['nonsense_count']
    return dict(validation, rows=rows, minimum_nonsense=minimum,
                tie_count=sum(row['nonsense_count'] == minimum for row in rows))
