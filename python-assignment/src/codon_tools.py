import csv

from Bio.Data import CodonTable


TABLE = CodonTable.unambiguous_dna_by_id[1]
STOP_CODONS = frozenset(TABLE.stop_codons)
BASES = tuple(sorted({base for codon in TABLE.forward_table for base in codon}))
CODONS_BY_AA = {}
for codon, amino_acid in sorted(TABLE.forward_table.items()):
    CODONS_BY_AA.setdefault(amino_acid, []).append(codon)

AMINO_ACIDS = tuple(sorted(CODONS_BY_AA))
MAX_COMBINATIONS = 10_000
TARGET_PATH = 'data/target_peptide.txt'
CODON_PATH = 'results/codon_risk.csv'
CODON_FIELDS = ('amino_acid', 'codon', 'nonsense_risk', 'is_min_risk_for_aa')


def load_target(path=TARGET_PATH):
    with open(path, encoding='utf-8') as source:
        return source.read().strip()


def validate_peptide(text):
    trimmed = text.strip()
    report = {'status': 'ok', 'position': None, 'peptide': trimmed.upper(),
              'combinations': None, 'character': None}
    if not trimmed:
        return dict(report, status='empty_input', position=1)
    if len(trimmed) < 2:
        return dict(report, status='peptide_too_short', position=2)
    if len(trimmed) > 6:
        return dict(report, status='peptide_too_long', position=7)

    combinations = 1
    for position, character in enumerate(trimmed, 1):
        if character == '*':
            return dict(report, status='stop_symbol_not_allowed', position=position)
        aa = character.upper()
        if aa not in CODONS_BY_AA:
            return dict(report, status='invalid_amino_acid', position=position,
                        character=character)
        combinations *= len(CODONS_BY_AA[aa])

    status = 'too_many_combinations' if combinations > MAX_COMBINATIONS else 'ok'
    return dict(report, status=status, combinations=combinations)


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
    rows = []
    for aa in AMINO_ACIDS if amino_acid is None else (amino_acid,):
        risks = [(codon, nonsense_risk(codon)) for codon in CODONS_BY_AA[aa]]
        minimum = min(risk for _, risk in risks)
        rows.extend(dict(amino_acid=aa, codon=codon, nonsense_risk=risk,
                         is_min_risk_for_aa=risk == minimum) for codon, risk in risks)
    return rows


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
