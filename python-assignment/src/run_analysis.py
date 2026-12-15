from .check_clinvar import (CLINVAR_FIELDS, CLINVAR_PATH, SPECTRUM_PATH,
                            SPECTRUM_SUMMARY_FIELDS, check_clinvar, spectrum_summary)
from .codon_tools import CODON_FIELDS, CODON_PATH, CODONS_BY_AA, codon_risk_rows, save_csv
from .design_robust import DEFAULT_TOP, DESIGN_FIELDS, DESIGN_PATH, design
from .mutation_model import COMPARISON_FIELDS, COMPARISON_PATH, model_facts, spectrum_comparison
from .plot_results import (plot_avoidability, plot_candidate_growth, plot_distribution,
                           plot_weighted_risk)


GROWTH_LENGTH = 24


def growth_profile(peptide, max_length=GROWTH_LENGTH):
    """입력 펩타이드를 반복해 길이를 늘렸을 때, 후보 수와 실제 계산량을 비교한다."""
    lengths, candidates, examined = [], [], []
    total, seen = 1, 0
    for index in range(max_length):
        aa = peptide[index % len(peptide)]
        total *= len(CODONS_BY_AA[aa])
        seen += len(CODONS_BY_AA[aa])
        lengths.append(index + 1)
        candidates.append(total)
        examined.append(seen)
    return lengths, candidates, examined


def analyze(peptide, top=DEFAULT_TOP, design_fn=design):
    report = design_fn(peptide, top)
    if report['status'] != 'ok':
        return report
    variants = check_clinvar()
    observed = {}
    for variant in variants:
        codon = variant['summary']['original_codon']
        observed[codon] = observed.get(codon, 0) + 1
    return dict(report, codon_rows=codon_risk_rows(), variants=variants,
                spectrum_rows=spectrum_summary(variants), observed_codons=observed,
                comparison_rows=spectrum_comparison(), facts=model_facts())


def save_results(report):
    variant_rows = [variant['summary'] for variant in report['variants']]
    save_csv(CODON_PATH, report['codon_rows'], CODON_FIELDS)
    save_csv(DESIGN_PATH, report['rows'], DESIGN_FIELDS)
    save_csv(CLINVAR_PATH, variant_rows, CLINVAR_FIELDS)
    save_csv(SPECTRUM_PATH, report['spectrum_rows'], SPECTRUM_SUMMARY_FIELDS)
    save_csv(COMPARISON_PATH, report['comparison_rows'], COMPARISON_FIELDS)
    figures = {
        'distribution': plot_distribution(report['distribution']),
        'avoidability': plot_avoidability(variant_rows),
        'weighted': plot_weighted_risk(report['codon_rows'], report['observed_codons']),
        'growth': plot_candidate_growth(*growth_profile(report['peptide'])),
    }
    return figures, variant_rows
