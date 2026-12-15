import streamlit as st

from src.check_clinvar import CLINVAR_FIELDS, SPECTRUM_SUMMARY_FIELDS
from src.codon_tools import (AMINO_ACIDS, CODON_FIELDS, MAX_PEPTIDE_LENGTH, codon_risk_rows,
                             csv_download, load_target, validate_peptide)
from src.design_robust import DEFAULT_TOP, DESIGN_FIELDS, design
from src.mutation_model import COMPARISON_FIELDS, WEIGHT_ROWS, describe_event
from src.run_analysis import analyze, save_results


st.set_page_config(page_title='코돈 선택과 조기 종결', layout='wide', initial_sidebar_state='auto')
st.html('''<style>
    [data-testid="stMarkdownContainer"] p { word-break: keep-all; overflow-wrap: anywhere; line-height: 1.7; }
    h1, h2, h3 { text-wrap: balance; }
    [data-testid="stMetricValue"] { font-variant-numeric: tabular-nums; }
    .dna-pick { color: #226658; font-family: ui-monospace, monospace;
        font-size: clamp(1.05rem, 3vw, 2.1rem); font-weight: 760; overflow-wrap: anywhere; }
</style>''')


@st.cache_data(max_entries=16, show_spinner='자리별 위험을 계산하는 중…')
def cached_design(peptide, top):
    return design(peptide, top)


def show_input_error(validation):
    place = validation['position']
    char = validation['character']
    messages = {
        'empty_input': '1번째 문자가 비어 있어요. 아미노산 기호를 2개 이상 입력해 주세요.',
        'peptide_too_short': f'{place}번째 문자가 없어요. 아미노산 기호를 2개 이상 입력해 주세요.',
        'peptide_too_long': f'{place}번째 문자부터는 입력할 수 없어요. '
                            f'{MAX_PEPTIDE_LENGTH:,}자 이하로 줄여 주세요.',
        'invalid_amino_acid': f'{place}번째 문자 {char!r}은(는) 표준 아미노산 1문자 기호가 아니에요.',
        'stop_symbol_not_allowed': f'{place}번째 문자 `*`는 종결 기호예요. 아미노산만 입력해 주세요.',
    }
    st.error(messages[validation['status']])


def download(label, filename, rows, fields):
    st.download_button(label, data=csv_download(rows, fields), file_name=filename,
                       mime='text/csv', on_click='ignore', key=filename)


def big_number(value):
    """후보 수는 자릿수가 쉽게 100자리를 넘으므로, 길면 지수 표기로 줄여 보여 준다."""
    if value < 10 ** 12:
        return f'{value:,}개'
    return f'{value:.3e}개 ({len(str(value))}자리)'


def show_variant_details(variant):
    summary = variant['summary']
    st.subheader(f"{summary['gene']} {summary['hgvs_c']} · {summary['protein_change']}")
    st.write(f"원래 코돈 `{summary['original_codon']}`의 {variant['position']}번째 염기에서 "
             f"`{variant['old_base']}→{variant['new_base']}`를 적용하면 "
             f"`{variant['new_codon']}`이 됩니다. 이 치환의 등급은 "
             f"**{summary['substitution_class']}**(가중치 {summary['substitution_weight']})이에요.")
    st.caption(f"원래 코돈을 종결로 바꾸는 치환: {' | '.join(describe_event(e) for e in variant['events'])}")
    st.dataframe(variant['risk_rows'], column_order=CODON_FIELDS, hide_index=True)
    download('선택한 변이의 동의 코돈 CSV', 'selected_variant_codons.csv',
             variant['risk_rows'], CODON_FIELDS)
    if variant['no_stop_after']:
        codons = ', '.join(variant['no_stop_after'])
        st.write(f"대신 `{codons}`을(를) 썼다면 같은 위치에 같은 치환을 적용해도 종결코돈이 생기지 않아요.")
    else:
        st.write('같은 치환을 적용할 수 있는 동의 코돈 중, 종결코돈이 생기지 않는 것은 없어요.')
    if variant['event_not_applicable']:
        codons = ', '.join(variant['event_not_applicable'])
        st.write(f"`{codons}`의 해당 위치는 출발 염기가 달라 이 치환 자체를 적용할 수 없어요.")
    st.caption('표의 yes/no는 이 치환 하나가 아니라 가능한 단일 치환 9개 모두에서 종결을 피할 수 있는지를 뜻해요.')


def main():
    st.sidebar.header('가정과 한계')
    st.sidebar.write('표준 유전암호표(id=1)를 사용해요. 한 번에 한 염기만 바뀐다고 가정해요.')
    st.sidebar.write('치환마다 일어나기 쉬운 정도가 다르다는 점은 세 등급의 가중치로만 반영해요. '
                     '각 코돈이 유전체에서 얼마나 자주 쓰이는지는 위험 계산에 넣지 않았어요.')
    st.sidebar.write('보고된 변이는 분류를 입력으로 받을 뿐이고, 병원성이나 환자별 위험을 예측하지 않아요.')
    st.sidebar.divider()
    st.sidebar.subheader('치환 가중치')
    st.sidebar.dataframe([{'등급': row['substitution_class'], '가중치': row['weight'],
                           '설명': row['description']} for row in WEIGHT_ROWS], hide_index=True)

    st.caption('프로그래밍기반데이터분석 · 단일 염기 치환 실험')
    st.title('코돈 선택과 조기 종결')
    st.markdown('같은 펩타이드를 만드는 DNA 중, 단일 염기 치환으로 종결코돈이 가장 적게 생기는 서열을 찾아요. '
                '후보를 전부 만들지 않고 자리별로 계산하기 때문에 긴 펩타이드도 바로 처리해요.')

    try:
        columns = st.columns([3, 1])
        text = columns[0].text_input(f'펩타이드 (2~{MAX_PEPTIDE_LENGTH:,}자)', value=load_target(),
                                     autocomplete='off')
        top = columns[1].number_input('표에 볼 상위 서열 수', min_value=1, max_value=500,
                                      value=DEFAULT_TOP, step=5)
        validation = validate_peptide(text)
        if validation['status'] != 'ok':
            show_input_error(validation)
            return
        report = analyze(validation['peptide'], int(top),
                         design_fn=lambda peptide, limit: cached_design(peptide, limit))
        figures, records = save_results(report)
    except (OSError, ValueError, KeyError) as error:
        st.error(f'분석을 완료하지 못했어요. 입력 파일과 저장 위치를 확인해 주세요. ({error})')
        return

    with st.container(border=True):
        st.subheader('추천 DNA 서열')
        st.html(f'<div class="dna-pick" translate="no">{report["recommended_sequence"]}</div>')
        summary = st.columns(4)
        summary[0].metric('넌센스 치환 최솟값', f"{report['minimum_nonsense']}건")
        summary[1].metric('가중 위험 최솟값', f"{report['minimum_weighted']}")
        summary[2].metric('최소 위험 동률', big_number(report['tie_count']))
        summary[3].metric('코돈 사용 점수', f"{report['recommended_usage_score']:.3f}")
        st.caption(f"정규화된 펩타이드 {report['peptide'][:60]}"
                   f"{'…' if len(report['peptide']) > 60 else ''} · "
                   f"전체 후보 {big_number(report['combinations'])} · "
                   f"1순위 기준은 가중 위험, 2순위는 사람 코돈 사용 빈도, 3순위는 사전순이에요. "
                   f"두 기준까지 같은 서열은 {big_number(report['tie_count_with_usage'])}예요.")

    st.header('상위 후보 서열')
    st.caption('후보를 전부 만들지 않고, 점수가 낮은 쪽부터 필요한 개수만 꺼내요. '
               'CSV에는 화면에 보이는 상위 목록이 들어가요.')
    st.dataframe(report['rows'], column_order=DESIGN_FIELDS, hide_index=True)
    download('상위 후보 CSV', 'design_summary.csv', report['rows'], DESIGN_FIELDS)

    st.header('치환은 똑같이 일어나지 않는다')
    facts = report['facts']
    marks = st.columns(4)
    marks[0].metric('종결이 될 수 있는 센스 코돈', f"{facts['sense_codons_reaching_stop']}개")
    marks[1].metric('종결을 만드는 치환 종류', f"{facts['distinct_substitutions']}가지")
    marks[2].metric('그중 CpG 전이', f"{facts['class_counts'].get('cpg_transition', 0)}가지")
    marks[3].metric('가중 위험 1위 코돈', f"{facts['highest_weighted_codon']}"
                                      f" ({facts['highest_weighted_risk']})")
    st.pyplot(figures['weighted'])
    st.caption('회색은 치환 9가지를 똑같이 센 기존 모델, 초록은 등급별 가중치를 적용한 값이에요. '
               '붉은 점은 입력 파일에 들어 있는 보고된 변이 수예요.')

    st.subheader('모델이 예측한 비율과 발표된 관측 비율')
    st.dataframe(report['comparison_rows'], column_order=COMPARISON_FIELDS, hide_index=True)
    st.caption('예측은 유전암호표에서 가능한 치환만으로 계산한 값이라, 코돈이 유전체에서 얼마나 '
               '자주 쓰이는지는 아직 들어 있지 않아요. 그래서 CAG>TAG처럼 흔한 코돈은 낮게 예측돼요.')

    st.header('보고된 넌센스 변이')
    st.caption(f'{len(records)}건이에요. 행을 선택하면 그 변이가 어떤 코돈에서 종결을 일으키지 않는지 볼 수 있어요.')
    table = st.dataframe(records, column_order=CLINVAR_FIELDS, hide_index=True, key='clinvar_table',
                         selection_mode='single-row', on_select='rerun')
    download('변이 분석 CSV', 'clinvar_check.csv', records, CLINVAR_FIELDS)
    charts = st.columns(2)
    with charts[0]:
        st.pyplot(figures['avoidability'])
        st.caption('위험도 0인 동의 코돈이 있는 경우와 없는 경우로 나눠 보여 줘요.')
    with charts[1]:
        st.dataframe(report['spectrum_rows'], column_order=SPECTRUM_SUMMARY_FIELDS, hide_index=True)
        st.caption('직접 고른 변이들이라 비율 자체를 사람 전체의 추정치로 읽으면 안 돼요.')
    download('변이 집계 CSV', 'clinvar_spectrum.csv', report['spectrum_rows'], SPECTRUM_SUMMARY_FIELDS)
    if table.selection.rows:
        show_variant_details(report['variants'][table.selection.rows[0]])
    else:
        picked = st.selectbox('목록에서 변이 선택', range(len(records)), index=None,
                              placeholder='변이를 선택해 주세요…',
                              format_func=lambda i: f"{records[i]['gene']} {records[i]['hgvs_c']}")
        if picked is not None:
            show_variant_details(report['variants'][picked])

    st.header('길이가 길어지면')
    growth = st.columns(2)
    with growth[0]:
        st.pyplot(figures['growth'])
        st.caption('후보 수는 아미노산 하나마다 최대 6배로 늘지만, 실제로 들여다보는 코돈 수는 '
                   '자리마다 최대 6개씩만 늘어요.')
    with growth[1]:
        st.pyplot(figures['distribution'])
        st.caption('넌센스 치환 수가 같은 서열이 각각 몇 개인지예요. 후보를 만들지 않고 '
                   '자리별 분포를 겹쳐서 계산해요.')

    st.header('아미노산별 코돈 위험도')
    aa = st.selectbox('아미노산 1문자 기호', AMINO_ACIDS)
    selected = codon_risk_rows(aa)
    st.caption(f'{aa}의 동의 코돈')
    st.dataframe(selected, column_order=CODON_FIELDS, hide_index=True)
    download('선택한 아미노산의 코돈 CSV', 'selected_amino_acid_codons.csv', selected, CODON_FIELDS)
    with st.expander('표준 센스 코돈 61개 전체 보기'):
        st.dataframe(report['codon_rows'], column_order=CODON_FIELDS, hide_index=True)
    download('전체 코돈 위험도 CSV', 'codon_risk.csv', report['codon_rows'], CODON_FIELDS)
    st.caption('이 분석의 CSV 4개와 그래프 PNG 4개는 results/에도 저장했어요.')


main()
