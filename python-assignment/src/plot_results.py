from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator


DISTRIBUTION_PATH = 'results/nonsense_distribution.png'
AVOIDABILITY_PATH = 'results/clinvar_avoidability.png'


def bar_figure(categories, counts, colors, xlabel, ylabel, title, path):
    fig = Figure(figsize=(6.1, 3.5), layout='constrained', facecolor='#f6fafb')
    ax = fig.subplots()
    ax.set_facecolor('#f6fafb')
    bars = ax.bar(categories, counts, color=colors, zorder=3, width=0.65)
    ax.bar_label(bars, padding=4, color='#193445')
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_ylim(0, max(1, max(counts)) * 1.18)
    ax.grid(axis='y', color='#dae4e8', zorder=0)
    ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(path, dpi=170)
    return fig


def plot_distribution(rows, path=DISTRIBUTION_PATH):
    frequencies = {}
    for row in rows:
        count = row['nonsense_count']
        frequencies[count] = frequencies.get(count, 0) + 1
    values = range(min(frequencies), max(frequencies) + 1)
    return bar_figure([str(value) for value in values],
                      [frequencies.get(value, 0) for value in values], '#247068',
                      'Nonsense substitutions (events / DNA sequence)', 'DNA sequences (count)',
                      'Nonsense count across all candidate sequences', path)


def plot_avoidability(rows, path=AVOIDABILITY_PATH):
    counts = {'yes': 0, 'no': 0}
    for row in rows:
        counts[row['avoidable_by_codon_choice']] += 1
    return bar_figure(['Yes', 'No'], list(counts.values()), ['#247068', '#8c4d3b'],
                      'Zero-risk synonymous codon available (category)', 'Reported variants (count)',
                      'Avoidability by codon choice', path)
