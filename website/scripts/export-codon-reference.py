"""Export local reference data for the separate browser-only website."""

import json

from src.check_clinvar import check_clinvar
from src.codon_tools import codon_risk_rows, load_target
from src.design_robust import classify_substitutions


rows = []
for row in codon_risk_rows():
    counts = classify_substitutions(row['codon'])
    if counts['nonsense_count'] != row['nonsense_risk']:
        raise ValueError(f"Risk mismatch for {row['codon']}")
    rows.append(dict(row, synonymous_count=counts['synonymous_count'],
                     missense_count=counts['missense_count']))

print(json.dumps({'default_peptide': load_target(), 'codons': rows,
                  'variants': check_clinvar()}, ensure_ascii=False, indent=2))
