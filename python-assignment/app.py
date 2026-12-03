import streamlit as st

from src.check_clinvar import CLINVAR_FIELDS
from src.codon_tools import AMINO_ACIDS, CODON_FIELDS, codon_risk_rows, csv_download, load_target, validate_peptide
from src.design_robust import DESIGN_FIELDS, exhaustive_design
from src.run_analysis import analyze, save_results


st.set_page_config(page_title='코돈 선택과 조기 종결', layout='wide', initial_sidebar_state='auto')
st.html('''<style>
    [data-testid="stMarkdownContainer"] p { word-break: keep-all; overflow-wrap: anywhere; line-height: 1.7; }
    h1, h2, h3 { text-wrap: balance; }
    [data-testid="stMetricValue"] { font-variant-numeric: tabular-nums; }
    .dna-pick { color: #226658; font-family: ui-monospace, monospace;
        font-size: clamp(1.15rem, 4vw, 2.6rem); font-weight: 760; overflow-wrap: anywhere; }
</style>''')


@st.cache_data(max_entries=16, show_spinner='가능한 DNA와 단일 염기 치환을 계산하는 중…')
def cached_design(peptide):
    return exhaustive_design(peptide)


def show_input_error(validation):
    status = validation['status']
    if status == 'too_many_combinations':
        count = validation['combinations']
        st.error(f'가능한 DNA가 {count:,}개로 10,000개를 넘어요. 더 짧은 펩타이드를 입력해 주세요.')
        return
    place = validation['position']
    char = validation['character']
    messages = {
        'empty_input': '1번째 문자가 비어 있어요. 아미노산 기호를 2~6개 입력해 주세요.',
        'peptide_too_short': f'{place}번째 문자가 없어요. 아미노산 기호를 2개 이상 입력해 주세요.',
        'peptide_too_long': f'{place}번째 문자부터는 입력할 수 없어요. 6자 이하로 줄여 주세요.',
        'invalid_amino_acid': f'{place}번째 문자 {char!r}은(는) 표준 아미노산 1문자 기호가 아니에요.',
        'stop_symbol_not_allowed': f'{place}번째 문자 `*`는 종결 기호예요. 아미노산만 입력해 주세요.',
    }
    st.error(messages[status])


def download(label, filename, rows, fields):
    st.download_button(label, data=csv_download(rows, fields), file_name=filename,
                       mime='text/csv', on_click='ignore', key=filename)


def show_variant_details(variant):
    summary = variant['summary']
    st.subheader(f"{summary['gene']} {summary['hgvs_c']} · {summary['protein_change']}")
    st.dataframe(variant['risk_rows'], hide_index=True)
    download('선택한 변이의 동의 코돈 CSV', 'selected_variant_codons.csv', variant['risk_rows'], CODON_FIELDS)
    st.write(f"원래 코돈 `{summary['original_codon']}`의 {variant['position']}번째 염기에서 "
             f"`{variant['old_base']}→{variant['new_base']}`를 적용하면 `{variant['new_codon']}`이 됩니다.")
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
    st.sidebar.write('표준 유전암호표(id=1)를 사용해요. 후보의 각 위치에서 가능한 세 가지 치환의 확률은 모두 같다고 가정해요.')
    st.sidebar.write('한 번에 한 염기만 바뀐다고 가정해요. 치환 맥락, 코돈 사용 편향, 발현, 스플라이싱, 여러 염기의 변화는 모델링하지 않아요.')
    st.sidebar.write('제공된 변이 8건을 사용한 가정적 분석이며, 병원성이나 환자별 위험을 예측하지 않아요.')
    st.caption('프로그래밍기반데이터분석 · 단일 염기 치환 실험')
    st.title('코돈 선택과 조기 종결')
    st.markdown('같은 펩타이드를 만드는 DNA 중, 단일 염기 치환으로 종결코돈이 가장 적게 생기는 서열을 찾아요.')

    try:
        text = st.text_input('펩타이드 (2~6자)', value=load_target(), autocomplete='off')
        validation = validate_peptide(text)
        if validation['status'] != 'ok':
            show_input_error(validation)
            return
        report = analyze(validation['peptide'], design_fn=cached_design)
        dist_fig, clinvar_fig, records = save_results(report)
    except (OSError, ValueError, KeyError) as error:
        st.error(f'분석을 완료하지 못했어요. 입력 파일과 저장 위치를 확인해 주세요. ({error})')
        return

    with st.container(border=True):
        st.subheader('추천 DNA 서열')
        st.html(f'<div class="dna-pick" translate="no">{report["recommended_sequence"]}</div>')
        summary = st.columns(3)
        summary[0].metric('넌센스 치환 최솟값', f"{report['minimum_nonsense']}건")
        summary[1].metric('최소 위험도 동률 (추천 포함)', f"{report['tie_count']:,}개")
        summary[2].metric('전체 후보 DNA', f"{report['combinations']:,}개")
        st.caption(f"정규화된 펩타이드: {report['peptide']} · 동률 중 사전순 첫 서열을 추천으로 표시해요.")

    st.header('전체 치환 결과')
    total = report['combinations']
    top = st.slider('표에서 볼 상위 서열 수', min_value=1, max_value=max(2, total),
                    value=min(20, total), disabled=total == 1, key=f'top_{total}')
    st.dataframe(report['rows'][:top], column_order=DESIGN_FIELDS, hide_index=True)
    download('전체 후보 CSV', 'design_summary.csv', report['rows'], DESIGN_FIELDS)

    st.header('ClinVar 변이 회피 가능성')
    st.caption('제공된 변이 8건이에요. 표의 행을 선택하면 해당 변이가 어떤 코돈에서 종결을 일으키지 않는지 볼 수 있어요.')
    table = st.dataframe(records, column_order=CLINVAR_FIELDS, hide_index=True, key='clinvar_table',
                         selection_mode='single-row', on_select='rerun')
    download('ClinVar 분석 CSV', 'clinvar_check.csv', records, CLINVAR_FIELDS)
    if table.selection.rows:
        show_variant_details(report['variants'][table.selection.rows[0]])
    else:
        picked = st.selectbox('목록에서 변이 선택', range(len(records)), index=None,
                              placeholder='변이를 선택해 주세요…',
                              format_func=lambda i: f"{records[i]['gene']} {records[i]['hgvs_c']}")
        if picked is not None:
            show_variant_details(report['variants'][picked])

    st.header('넌센스 분포와 변이 회피 건수')
    charts = st.columns(2)
    with charts[0]:
        st.pyplot(dist_fig)
        st.caption('후보 DNA 전체에서 넌센스 치환 수가 같은 서열이 각각 몇 개인지 보여 줘요.')
    with charts[1]:
        st.pyplot(clinvar_fig)
        st.caption('변이 8건을 위험도 0인 동의 코돈이 있는 경우와 없는 경우로 나눠 보여 줘요.')

    st.header('아미노산별 코돈 위험도')
    aa = st.selectbox('아미노산 1문자 기호', AMINO_ACIDS)
    selected = codon_risk_rows(aa)
    st.caption(f'{aa}의 동의 코돈')
    st.dataframe(selected, hide_index=True)
    download('선택한 아미노산의 코돈 CSV', 'selected_amino_acid_codons.csv', selected, CODON_FIELDS)
    with st.expander('표준 센스 코돈 61개 전체 보기'):
        st.dataframe(report['codon_rows'], hide_index=True)
    download('전체 코돈 위험도 CSV', 'codon_risk.csv', report['codon_rows'], CODON_FIELDS)
    st.caption('이 분석의 CSV 3개와 그래프 PNG 2개는 results/에도 저장했어요.')


main()
