from .check_clinvar import CLINVAR_FIELDS, CLINVAR_PATH, check_clinvar
from .codon_tools import CODON_FIELDS, CODON_PATH, codon_risk_rows, save_csv
from .design_robust import DESIGN_FIELDS, DESIGN_PATH, exhaustive_design
from .plot_results import plot_avoidability, plot_distribution


def analyze(peptide, design_fn=exhaustive_design):
    design = design_fn(peptide)
    if design['status'] != 'ok':
        return design
    return dict(design, codon_rows=codon_risk_rows(), variants=check_clinvar())


def save_results(report):
    variant_rows = [variant['summary'] for variant in report['variants']]
    save_csv(CODON_PATH, report['codon_rows'], CODON_FIELDS)
    save_csv(DESIGN_PATH, report['rows'], DESIGN_FIELDS)
    save_csv(CLINVAR_PATH, variant_rows, CLINVAR_FIELDS)
    distribution = plot_distribution(report['rows'])
    avoidability = plot_avoidability(variant_rows)
    return distribution, avoidability, variant_rows
