"""브라우저 전용 웹사이트가 읽을 참조 데이터를 내보낸다.

웹사이트는 유전암호표를 다시 구현하지 않는다. 여기서 Biopython으로 계산한 값을
JSON으로 내보내고, 웹사이트는 그 값을 자리별로 더하기만 한다.
"""

import json

from src.check_clinvar import check_clinvar, spectrum_summary
from src.codon_tools import CODON_USAGE, codon_risk_rows, load_target
from src.design_robust import PROFILES
from src.mutation_model import WEIGHT_ROWS, model_facts, spectrum_comparison


rows = []
for row in codon_risk_rows():
    profile = PROFILES[row['codon']]
    if profile['nonsense'] != row['nonsense_risk']:
        raise ValueError(f"Risk mismatch for {row['codon']}")
    rows.append(dict(row, synonymous_count=profile['synonymous'],
                     missense_count=profile['missense'],
                     relative_frequency=CODON_USAGE[row['codon']]))

variants = check_clinvar()
print(json.dumps({
    'default_peptide': load_target(),
    'codons': rows,
    'variants': variants,
    'variant_spectrum': spectrum_summary(variants),
    'comparison': spectrum_comparison(),
    'weights': WEIGHT_ROWS,
    'facts': model_facts(),
}, ensure_ascii=False, indent=2))
