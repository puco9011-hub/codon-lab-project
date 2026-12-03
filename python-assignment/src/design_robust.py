from itertools import product

from Bio.Seq import Seq

from .codon_tools import CODONS_BY_AA, TABLE, nonsense_risk, single_substitutions, validate_peptide


DESIGN_PATH = 'results/design_summary.csv'
DESIGN_FIELDS = ('rank', 'dna_sequence', 'synonymous_count', 'missense_count',
                 'nonsense_count', 'total_substitutions')


def classify_substitutions(dna):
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


def exhaustive_design(text):
    validation = validate_peptide(text)
    if validation['status'] != 'ok':
        return validation

    peptide = validation['peptide']
    rows = [classify_substitutions(''.join(codons))
            for codons in product(*(CODONS_BY_AA[aa] for aa in peptide))]
    rows.sort(key=lambda row: (row['nonsense_count'], row['dna_sequence']))
    for rank, row in enumerate(rows, 1):
        row['rank'] = rank

    best = rows[0]
    minimum = best['nonsense_count']
    if minimum != independent_minimum(peptide):
        raise ValueError('전수 탐색 결과가 코돈별 최소 위험도 합과 일치하지 않습니다.')
    return dict(validation, rows=rows, recommended_sequence=best['dna_sequence'],
                minimum_nonsense=minimum,
                tie_count=sum(row['nonsense_count'] == minimum for row in rows))
