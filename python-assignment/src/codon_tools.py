import csv

from Bio.Data import CodonTable


TABLE = CodonTable.unambiguous_dna_by_id[1]
STOP_CODONS = frozenset(TABLE.stop_codons)
BASES = tuple(sorted({base for codon in TABLE.forward_table for base in codon}))
CODONS_BY_AA = {}
for codon, amino_acid in sorted(TABLE.forward_table.items()):
    CODONS_BY_AA.setdefault(amino_acid, []).append(codon)

AMINO_ACIDS = tuple(sorted(CODONS_BY_AA))

# 전수 탐색은 작은 입력에서만 쓴다. 긴 펩타이드는 자리별 독립성을 이용한
# 계산(design_robust)이 처리하므로, 이 상한은 '분석 가능 길이'가 아니라
# '전수 탐색으로도 확인해 볼 수 있는 길이'다.
EXHAUSTIVE_LIMIT = 200_000
MAX_PEPTIDE_LENGTH = 2_000

TARGET_PATH = 'data/target_peptide.txt'
CODON_PATH = 'results/codon_risk.csv'
USAGE_PATH = 'data/codon_usage_h_sapiens_9606.csv'
CODON_FIELDS = ('amino_acid', 'codon', 'nonsense_risk', 'weighted_nonsense_risk',
                'relative_frequency', 'is_min_risk_for_aa', 'is_min_weighted_for_aa',
                'nonsense_events')


def load_target(path=TARGET_PATH):
    with open(path, encoding='utf-8') as source:
        return source.read().strip()


def load_codon_usage(path=USAGE_PATH):
    """사람(taxid 9606) 코돈 사용 빈도를 읽는다.

    값은 '같은 아미노산을 지정하는 코돈 중 이 코돈이 쓰이는 비율'이다.
    아미노산마다 합이 1이 되는지 검사해, 파일이 망가지면 조용히 넘어가지 않는다.
    """
    usage = {}
    with open(path, encoding='utf-8', newline='') as source:
        for row in csv.DictReader(source):
            if row['codon'] in TABLE.forward_table:
                usage[row['codon']] = float(row['relative_frequency'])
    missing = set(TABLE.forward_table) - set(usage)
    if missing:
        raise ValueError(f'코돈 사용 빈도가 없는 센스 코돈이 있습니다: {sorted(missing)}')
    for aa, codons in CODONS_BY_AA.items():
        total = sum(usage[codon] for codon in codons)
        if abs(total - 1.0) > 0.05:
            raise ValueError(f'{aa}의 코돈 사용 빈도 합이 1에서 벗어납니다: {total:.3f}')
    return usage


CODON_USAGE = load_codon_usage()


def validate_peptide(text):
    trimmed = text.strip()
    report = {'status': 'ok', 'position': None, 'peptide': trimmed.upper(),
              'combinations': None, 'character': None}
    if not trimmed:
        return dict(report, status='empty_input', position=1)
    if len(trimmed) < 2:
        return dict(report, status='peptide_too_short', position=2)
    if len(trimmed) > MAX_PEPTIDE_LENGTH:
        return dict(report, status='peptide_too_long', position=MAX_PEPTIDE_LENGTH + 1)

    combinations = 1
    for position, character in enumerate(trimmed, 1):
        if character == '*':
            return dict(report, status='stop_symbol_not_allowed', position=position)
        aa = character.upper()
        if aa not in CODONS_BY_AA:
            return dict(report, status='invalid_amino_acid', position=position,
                        character=character)
        combinations *= len(CODONS_BY_AA[aa])

    return dict(report, combinations=combinations)


def single_substitutions(dna):
    for position, current in enumerate(dna):
        for alternative in BASES:
            if current != alternative:
                yield dna[:position] + alternative + dna[position + 1:]


def nonsense_risk(codon):
    if codon not in TABLE.forward_table:
        raise ValueError(f'표준 센스 코돈이 아닙니다: {codon!r}')
    return sum(mutant in STOP_CODONS for mutant in single_substitutions(codon))


def codon_risk_rows(amino_acid=None):
    """코돈별 균등 위험·가중 위험·사람 코돈 사용 빈도를 한 표로 합친다."""
    from .mutation_model import spectrum_rows

    return [dict(row, relative_frequency=CODON_USAGE[row['codon']])
            for row in spectrum_rows(amino_acid)]


def save_csv(path, rows, fields):
    with open(path, 'w', encoding='utf-8', newline='') as output:
        write_csv(output, rows, fields)


def write_csv(output, rows, fields):
    writer = csv.DictWriter(output, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)


def csv_download(rows, fields):
    class Buffer:
        def __init__(self):
            self.lines = []

        def write(self, line):
            self.lines.append(line)

    buffer = Buffer()
    write_csv(buffer, rows, fields)
    return ''.join(buffer.lines).encode('utf-8')
