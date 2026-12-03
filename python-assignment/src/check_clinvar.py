import csv

from Bio.Seq import Seq

from .codon_tools import TABLE, codon_risk_rows, nonsense_risk


CLINVAR_INPUT = 'data/clinvar_nonsense.csv'
CLINVAR_PATH = 'results/clinvar_check.csv'
CLINVAR_FIELDS = ('gene', 'hgvs_c', 'protein_change', 'original_codon', 'amino_acid',
                  'original_codon_risk', 'min_risk_among_synonymous', 'safer_codon_examples',
                  'avoidable_by_codon_choice', 'condition', 'source')


def variant_details(record):
    original, new = record['original_codon'], record['new_codon']
    original_risk = nonsense_risk(original)
    amino_acid = str(Seq(original).translate(table=TABLE.id))
    differences = [index for index, pair in enumerate(zip(original, new)) if pair[0] != pair[1]]
    if (len(new) != 3 or str(Seq(new).translate(table=TABLE.id)) != '*'
            or len(differences) != 1 or amino_acid != record['amino_acid']):
        raise ValueError(f"입력 변이의 단일 치환 또는 번역이 맞지 않습니다: {record['hgvs_c']}")

    site = differences[0]
    old_base, new_base = original[site], new[site]
    risk_rows = codon_risk_rows(amino_acid)
    no_stop_after = []
    event_not_applicable = []
    for row in risk_rows:
        codon = row['codon']
        if codon[site] != old_base:
            event_not_applicable.append(codon)
        else:
            mutant = codon[:site] + new_base + codon[site + 1:]
            if str(Seq(mutant).translate(table=TABLE.id)) != '*':
                no_stop_after.append(codon)

    min_risk = min(row['nonsense_risk'] for row in risk_rows)
    summary = {field: record[field] for field in
               ('gene', 'hgvs_c', 'protein_change', 'original_codon', 'condition', 'source')}
    summary.update(amino_acid=amino_acid, original_codon_risk=original_risk,
                   min_risk_among_synonymous=min_risk,
                   safer_codon_examples='; '.join(row['codon'] for row in risk_rows
                                                  if row['nonsense_risk'] < original_risk),
                   avoidable_by_codon_choice='yes' if min_risk == 0 else 'no')
    return dict(summary=summary, risk_rows=risk_rows, position=site + 1, old_base=old_base,
                new_base=new_base, new_codon=new, no_stop_after=no_stop_after,
                event_not_applicable=event_not_applicable)


def check_clinvar(path=CLINVAR_INPUT):
    with open(path, encoding='utf-8', newline='') as source:
        return [variant_details(row) for row in csv.DictReader(source)]
