"""실제 사람 변이 스펙트럼을 반영한 단일 염기 치환 가중치.

기존 모델은 코돈 하나에 가능한 단일 치환 9가지의 확률이 모두 같다고 가정했다.
실제 사람 생식세포에서는 그렇지 않다. 이 모듈은 치환을 세 등급으로 나누고
`data/mutation_weights.csv`에 적힌 가중치를 읽어 '가중 넌센스 위험'을 계산한다.

등급과 근거는 데이터 파일에 함께 적었다. 가중치는 코드에 박아 넣지 않고
데이터로 두어, 값을 바꿔도 코드를 고치지 않도록 했다.
"""

import csv

from .codon_tools import AMINO_ACIDS, CODONS_BY_AA, STOP_CODONS, TABLE


WEIGHTS_PATH = 'data/mutation_weights.csv'
PUBLISHED_PATH = 'data/published_nonsense_spectrum.csv'
COMPARISON_PATH = 'results/spectrum_comparison.csv'
COMPARISON_FIELDS = ('item', 'kind', 'uniform_percent', 'weighted_percent',
                     'published_percent', 'source')
WEIGHT_FIELDS = ('substitution_class', 'weight', 'description', 'evidence')
SPECTRUM_FIELDS = ('amino_acid', 'codon', 'nonsense_risk', 'weighted_nonsense_risk',
                   'is_min_risk_for_aa', 'is_min_weighted_for_aa', 'nonsense_events')
TRANSITIONS = frozenset({('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')})


def load_weights(path=WEIGHTS_PATH):
    with open(path, encoding='utf-8', newline='') as source:
        rows = list(csv.DictReader(source))
    weights = {row['substitution_class']: int(row['weight']) for row in rows}
    missing = {'cpg_transition', 'transition', 'transversion'} - set(weights)
    if missing:
        raise ValueError(f'가중치 파일에 없는 등급입니다: {sorted(missing)}')
    return weights, rows


WEIGHTS, WEIGHT_ROWS = load_weights()


def substitution_class(codon, site, new_base):
    """코돈 안에서 일어난 치환 하나를 세 등급 중 하나로 분류한다.

    CpG(5'-CG-3')의 메틸화된 C는 탈아미노화로 T가 되기 쉽다. 그래서 C>T는
    바로 뒤가 G일 때, G>A는 바로 앞이 C일 때 가장 빠른 등급이 된다.
    """
    old_base = codon[site]
    if old_base == new_base:
        raise ValueError(f'같은 염기로의 치환입니다: {codon} {site + 1}번째')
    if (old_base, new_base) not in TRANSITIONS:
        return 'transversion'
    if old_base == 'C' and site < 2 and codon[site + 1] == 'G':
        return 'cpg_transition'
    if old_base == 'G' and site > 0 and codon[site - 1] == 'C':
        return 'cpg_transition'
    return 'transition'


def nonsense_events(codon):
    """이 코돈을 종결코돈으로 바꾸는 단일 치환을 모두 모아 등급과 가중치를 붙인다."""
    events = []
    for site in range(3):
        for new_base in 'ACGT':
            if new_base == codon[site]:
                continue
            mutant = codon[:site] + new_base + codon[site + 1:]
            if mutant not in STOP_CODONS:
                continue
            kind = substitution_class(codon, site, new_base)
            events.append({'position': site + 1, 'old_base': codon[site], 'new_base': new_base,
                           'stop_codon': mutant, 'substitution_class': kind,
                           'weight': WEIGHTS[kind]})
    return events


def weighted_nonsense_risk(codon):
    return sum(event['weight'] for event in nonsense_events(codon))


def describe_event(event):
    return (f"{event['position']}번째 {event['old_base']}>{event['new_base']} → "
            f"{event['stop_codon']} ({event['substitution_class']}, 가중치 {event['weight']})")


def spectrum_rows(amino_acid=None):
    """아미노산별 코돈의 균등 위험과 가중 위험을 한 표로 만든다."""
    rows = []
    for aa in AMINO_ACIDS if amino_acid is None else (amino_acid,):
        entries = []
        for codon in CODONS_BY_AA[aa]:
            events = nonsense_events(codon)
            entries.append((codon, len(events), sum(e['weight'] for e in events), events))
        min_plain = min(count for _, count, _, _ in entries)
        min_weighted = min(total for _, _, total, _ in entries)
        for codon, count, total, events in entries:
            rows.append({'amino_acid': aa, 'codon': codon, 'nonsense_risk': count,
                         'weighted_nonsense_risk': total,
                         'is_min_risk_for_aa': count == min_plain,
                         'is_min_weighted_for_aa': total == min_weighted,
                         'nonsense_events': ' | '.join(describe_event(e) for e in events)})
    return rows


def load_published(path=PUBLISHED_PATH):
    with open(path, encoding='utf-8', newline='') as source:
        return list(csv.DictReader(source))


def spectrum_comparison(path=PUBLISHED_PATH):
    """균등 모델과 가중 모델이 예측하는 비율을, 발표된 관측 비율과 나란히 놓는다.

    예측은 '유전암호표에서 가능한 치환'만 가지고 계산한 것이라, 각 코돈이 사람
    유전체에서 얼마나 자주 쓰이는지는 아직 반영하지 않았다. 그래서 값이 꼭
    맞아떨어질 수는 없고, 어느 쪽으로 치우치는지를 읽는 표다.
    """
    events = [(codon, event) for codon in TABLE.forward_table for event in nonsense_events(codon)]
    plain_total = len(events)
    weighted_total = sum(event['weight'] for _, event in events)

    def shares(predicate):
        plain = sum(1 for codon, event in events if predicate(codon, event))
        weighted = sum(event['weight'] for codon, event in events if predicate(codon, event))
        return round(100 * plain / plain_total, 1), round(100 * weighted / weighted_total, 1)

    rows = []
    for record in load_published(path):
        item = record['item']
        if record['kind'] == 'stop_codon':
            uniform, weighted = shares(lambda codon, event, stop=item: event['stop_codon'] == stop)
        else:
            source_codon, stop = item.split('>')
            uniform, weighted = shares(
                lambda codon, event, s=source_codon, t=stop: codon == s and event['stop_codon'] == t)
        rows.append({'item': item, 'kind': record['kind'], 'uniform_percent': uniform,
                     'weighted_percent': weighted,
                     'published_percent': float(record['published_percent']),
                     'source': record['source']})
    return rows


def model_facts():
    """프로그램이 유전암호표에서 직접 세어 확인하는 구조적 사실."""
    codons = [codon for codon in TABLE.forward_table if nonsense_events(codon)]
    events = [event for codon in codons for event in nonsense_events(codon)]
    classes = {}
    for event in events:
        classes[event['substitution_class']] = classes.get(event['substitution_class'], 0) + 1
    ranked = sorted(codons, key=lambda codon: -weighted_nonsense_risk(codon))
    return {'sense_codons_reaching_stop': len(codons),
            'distinct_substitutions': len(events),
            'class_counts': classes,
            'highest_weighted_codon': ranked[0],
            'highest_weighted_risk': weighted_nonsense_risk(ranked[0]),
            'stop_codon_counts': {stop: sum(event['stop_codon'] == stop for event in events)
                                  for stop in sorted(STOP_CODONS)}}
