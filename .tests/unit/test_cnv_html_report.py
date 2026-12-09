import pytest
from pathlib import Path
import re
import sys

TEST_DIR = Path(__file__).parent.resolve()
SCRIPT_DIR = TEST_DIR / "../../workflow/scripts"
sys.path.insert(0, str(SCRIPT_DIR))

from cnv_html_report import create_report, format_summary_value, get_sample_name, read_summary_value, summary_sections


def test_get_sample_name():
    class MockWildcards:
        def __init__(self, sample):
            self.sample = sample

    assert get_sample_name(MockWildcards("sample")) == "sample"
    assert get_sample_name(MockWildcards("sample.type")) == "sample.type"
    assert get_sample_name(MockWildcards("2021.CC.13_T")) == "2021.CC.13_T"


class Wildcards:
    sample = "S1"
    type = "T"


TMB = dict(name="TMB", section="Biomarkers", format="key_value", key="TMB:", decimals=1,
           classes=[dict(below=10, label="Låg"), dict(label="Hög")])
MSI = dict(name="MSI", section="Biomarkers", format="tsv", column="%", decimals=1, unit="%",
           classes=[dict(below=2.5, label="MSS"), dict(below=6, label="Gråzon"), dict(label="MSI")])


def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return str(tmp_path / name.replace("S1_T", "{sample}_{type}"))


def test_read_summary_value_key_value(tmp_path):
    item = dict(TMB, file=write(tmp_path, "S1_T.TMB.txt", "TMB:\t12.4731\nNumber of variants:\t15\n"))
    assert read_summary_value(item, Wildcards()) == "12.4731"


def test_read_summary_value_key_missing(tmp_path):
    item = dict(TMB, file=write(tmp_path, "S1_T.TMB.txt", "Number of variants:\t15\n"))
    with pytest.raises(ValueError, match="not found"):
        read_summary_value(item, Wildcards())


def test_read_summary_value_tsv(tmp_path):
    item = dict(MSI, file=write(tmp_path, "S1_T.msi", "Total_Number_of_Sites\tNumber_of_Somatic_Sites\t%\n412\t17\t4.13\n"))
    assert read_summary_value(item, Wildcards()) == "4.13"


def test_read_summary_value_csv(tmp_path):
    item = dict(name="Sex", format="csv", column="Sex", file=write(
        tmp_path, "S1_T.csv", '"Sampleid","Purity","Ploidy","Sex"\n"S1_T",0.42,2.05,"F"\n'))
    assert read_summary_value(item, Wildcards()) == "F"


def test_read_summary_value_picard(tmp_path):
    item = dict(name="Median coverage", format="picard", column="MEDIAN_TARGET_COVERAGE", file=write(
        tmp_path, "S1_T.HsMetrics.txt",
        "## htsjdk.samtools.metrics.StringHeader\n# CollectHsMetrics\n\n## METRICS CLASS\tHsMetrics\n"
        "BAIT_SET\tMEDIAN_TARGET_COVERAGE\nGMS560\t786\n\n## HISTOGRAM\tjava.lang.Integer\ncoverage\tcount\n0\t120\n"))
    assert read_summary_value(item, Wildcards()) == "786"


def test_read_summary_value_column_missing(tmp_path):
    item = dict(MSI, column="Score", file=write(tmp_path, "S1_T.msi", "Total_Number_of_Sites\t%\n412\t4.13\n"))
    with pytest.raises(ValueError, match="column 'Score' not found"):
        read_summary_value(item, Wildcards())


def test_read_summary_value_no_data_row(tmp_path):
    item = dict(MSI, file=write(tmp_path, "S1_T.msi", "Total_Number_of_Sites\t%\n"))
    with pytest.raises(ValueError, match="no data row"):
        read_summary_value(item, Wildcards())


@pytest.mark.parametrize("raw, expected", [
    ("9.99", ("10.0", "Låg")),
    ("10", ("10.0", "Hög")),
    ("12.4731", ("12.5", "Hög")),
])
def test_format_summary_value_tmb_classes(raw, expected):
    assert format_summary_value(TMB, raw) == expected


@pytest.mark.parametrize("raw, expected", [
    ("2.49", ("2.5%", "MSS")),
    ("2.5", ("2.5%", "Gråzon")),
    ("5.99", ("6.0%", "Gråzon")),
    ("6", ("6.0%", "MSI")),
])
def test_format_summary_value_msi_classes(raw, expected):
    assert format_summary_value(MSI, raw) == expected


def test_format_summary_value_scale():
    item = dict(name="Kontamination", scale=100, decimals=1, unit="%")
    assert format_summary_value(item, "0.0123") == ("1.2%", None)


def test_format_summary_value_without_decimals():
    assert format_summary_value(dict(name="Median coverage"), "786") == ("786", None)


@pytest.mark.parametrize("raw, expected", [("F", ("F", None)), ("", ("NA", None)), ("NaN", ("NA", None))])
def test_format_summary_value_not_a_number(raw, expected):
    assert format_summary_value(TMB, raw) == expected


def test_summary_sections_keep_order(tmp_path):
    tmb = dict(TMB, file=write(tmp_path, "S1_T.TMB.txt", "TMB:\t3.2\n"))
    coverage = dict(name="Median coverage", section="QC", format="key_value", key="median:",
                    file=write(tmp_path, "S1_T.cov", "median:\t786\n"))
    msi = dict(MSI, file=write(tmp_path, "S1_T.msi", "%\n7.1\n"))
    assert summary_sections([tmb, coverage, msi], Wildcards()) == [
        dict(name="Biomarkers", entries=[
            dict(name="TMB", value="3.2", class_label="Låg"),
            dict(name="MSI", value="7.1%", class_label="MSI"),
        ]),
        dict(name="QC", entries=[dict(name="Median coverage", value="786", class_label=None)]),
    ]


def test_create_report_renders_summary_box(tmp_path):
    json_file = tmp_path / "cnv.json"
    json_file.write_text("{}")
    tmb = dict(TMB, file=write(tmp_path, "S1_T.TMB.txt", "TMB:\t12.4731\n"))
    out = create_report(TEST_DIR / "../../workflow/templates/cnv_html_report/index.html", json_file, [], [], True, [],
                        0.5, 2.0, "pathology", Wildcards(), False, False, False, False, False, None, False, [tmb])
    rows = re.findall(r'<tr class="summary-item">\s*<th>(.*?)</th>\s*<td>(.*?)</td>\s*<td>(.*?)</td>', out)
    assert rows == [("TMB", "12.5", "Hög")]
    assert re.search(r'<tr class="summary-heading">\s*<th colspan="4">Biomarkers</th>', out)


def test_create_report_without_summary_has_no_box(tmp_path):
    json_file = tmp_path / "cnv.json"
    json_file.write_text("{}")
    out = create_report(TEST_DIR / "../../workflow/templates/cnv_html_report/index.html", json_file, [], [], True, [],
                        0.5, 2.0, "pathology", Wildcards(), False, False, False, False, False)
    assert 'id="sample-summary"' not in out
