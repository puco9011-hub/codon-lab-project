from matplotlib import font_manager, rcParams
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator


def pick_korean_font():
    """한글 글꼴이 있으면 쓰고, 없으면 영어 라벨로 떨어진다.

    글꼴이 없는 환경에서 한글을 그리면 네모로 깨지므로, 깨진 그림을 내는 대신
    영어 라벨을 쓴다. 어느 쪽을 썼는지는 KOREAN 값으로 알 수 있다.
    """
    available = {font.name for font in font_manager.fontManager.ttflist}
    for name in ('Noto Sans CJK KR', 'NanumGothic', 'Malgun Gothic', 'AppleGothic',
                 'Noto Sans KR', 'Pretendard'):
        if name in available:
            return name
    return None


FONT = pick_korean_font()
KOREAN = FONT is not None
if KOREAN:
    rcParams['font.family'] = FONT
rcParams['axes.unicode_minus'] = False
rcParams.update({'font.size': 11.5, 'axes.titlesize': 14, 'axes.labelsize': 12.5,
                 'xtick.labelsize': 11, 'ytick.labelsize': 11, 'legend.fontsize': 11})


def label(korean, english):
    return korean if KOREAN else english


DISTRIBUTION_PATH = 'results/nonsense_distribution.png'
AVOIDABILITY_PATH = 'results/clinvar_avoidability.png'
SPECTRUM_PATH = 'results/codon_weighted_risk.png'
GROWTH_PATH = 'results/candidate_growth.png'

INK = '#193445'
GREEN = '#247068'
RUST = '#8c4d3b'
SAND = '#c7a14a'
PAPER = '#f6fafb'


def new_axes(height=3.5, width=6.4):
    fig = Figure(figsize=(width, height), layout='constrained', facecolor=PAPER)
    ax = fig.subplots()
    ax.set_facecolor(PAPER)
    ax.grid(axis='y', color='#dae4e8', zorder=0)
    ax.spines[['top', 'right']].set_visible(False)
    return fig, ax


def bar_figure(categories, counts, colors, xlabel, ylabel, title, path, logy=False):
    fig, ax = new_axes()
    bars = ax.bar(categories, counts, color=colors, zorder=3, width=0.65)
    ax.bar_label(bars, padding=4, color=INK, fontsize=11)
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    if logy:
        ax.set_yscale('log')
    else:
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_ylim(0, max(1, max(counts)) * 1.18)
    fig.savefig(path, dpi=170)
    return fig


def plot_distribution(distribution, path=DISTRIBUTION_PATH):
    """넌센스 치환 수별 후보 개수. 후보를 만들지 않고 계산한 분포를 그대로 그린다."""
    values = range(min(distribution), max(distribution) + 1)
    counts = [distribution.get(value, 0) for value in values]
    return bar_figure([str(value) for value in values], counts, GREEN,
                      label('넌센스 치환 (건 / 서열)', 'Nonsense substitutions (events / sequence)'),
                      label('후보 DNA (개)', 'DNA sequences (count)'),
                      label('후보 DNA의 넌센스 분포', 'Nonsense count across candidates'), path,
                      logy=max(counts) > 10_000)


def plot_avoidability(rows, path=AVOIDABILITY_PATH):
    counts = {'yes': 0, 'no': 0}
    for row in rows:
        counts[row['avoidable_by_codon_choice']] += 1
    return bar_figure([label('가능', 'Yes'), label('불가', 'No')],
                      [counts['yes'], counts['no']], [GREEN, RUST],
                      label('위험도 0인 동의 코돈 존재 여부', 'Zero-risk synonymous codon available'),
                      label('보고된 변이 (건)', 'Reported variants (count)'),
                      label('코돈 선택으로 피할 수 있었나', 'Avoidability by codon choice'), path)


def plot_weighted_risk(codon_rows, observed, path=SPECTRUM_PATH):
    """종결코돈이 될 수 있는 18개 코돈을, 균등 위험과 가중 위험으로 나란히 비교한다."""
    risky = sorted((row for row in codon_rows if row['nonsense_risk'] > 0),
                   key=lambda row: (-row['weighted_nonsense_risk'], row['codon']))
    labels = [f"{row['codon']} ({row['amino_acid']})" for row in risky]
    positions = range(len(risky))
    fig, ax = new_axes(height=4.5, width=7.0)
    ax.bar([p - 0.21 for p in positions], [row['nonsense_risk'] for row in risky],
           width=0.42, color='#9fb8bd', zorder=3,
           label=label('균등 모델 (치환 건수)', 'Uniform model (event count)'))
    ax.bar([p + 0.21 for p in positions], [row['weighted_nonsense_risk'] for row in risky],
           width=0.42, color=GREEN, zorder=3,
           label=label('치환 스펙트럼 가중 위험', 'Mutation-spectrum weighted risk'))
    marked = [observed.get(row['codon'], 0) for row in risky]
    if any(marked):
        ax.plot(list(positions), marked, marker='o', linestyle='none', color=RUST,
                zorder=4, label=label('입력 파일의 보고된 변이 수', 'Reported variants in the input'))
    ax.set_xticks(list(positions), labels, rotation=55, ha='right', fontsize=10.5)
    ax.set(xlabel=label('단일 치환으로 종결코돈이 될 수 있는 센스 코돈',
                        'Sense codon a single substitution can turn into a stop'),
           ylabel=label('위험 / 변이 건수', 'Risk / variant count'),
           title=label('균등 위험 vs 치환 스펙트럼 가중 위험',
                       'Uniform risk vs. mutation-spectrum weighted risk'))
    ax.legend(frameon=False)
    fig.savefig(path, dpi=170)
    return fig


def plot_candidate_growth(lengths, candidates, examined, path=GROWTH_PATH):
    """길이에 따라 후보 수는 폭발하지만 계산량은 선형으로 는다는 것을 보여 준다."""
    fig, ax = new_axes()
    ax.plot(lengths, candidates, marker='o', color=RUST, zorder=3,
            label=label('후보 DNA 서열 수 (조합)', 'Candidate DNA sequences (combinatorial)'))
    ax.plot(lengths, examined, marker='s', color=GREEN, zorder=3,
            label=label('프로그램이 실제로 보는 코돈 수', 'Codons the program actually inspects'))
    ax.set_yscale('log')
    ax.set(xlabel=label('펩타이드 길이 (아미노산 수)', 'Peptide length (amino acids)'),
           ylabel=label('개수 (로그 눈금)', 'Count (log scale)'),
           title=label('후보를 전부 만드는 방식이 왜 멈추는가',
                       'Why enumerating every candidate stops working'))
    ax.legend(frameon=False)
    fig.savefig(path, dpi=170)
    return fig
