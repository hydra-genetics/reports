import csv
from jinja2 import Template
import math
from pathlib import Path
import sys
import time


def get_sample_name(wildcards):
    return wildcards.sample


def parse_table(table_def):
    tsv_path = table_def["path"].format(**snakemake.wildcards)
    with open(tsv_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        header = reader.fieldnames
        table_data = list(reader)

    if len(table_data) == 0 and not header:
        raise ValueError(f"empty table in {tsv_path}")

    return {
        "name": table_def.get("name", ""),
        "description": table_def.get("description", ""),
        "header": header,
        "data": table_data,
    }


def purity_ploidy_items(purity_ploidy):
    if not purity_ploidy:
        return []
    labels = [("tc_pathology", "TC pathology"), ("tc_purecn", "TC PureCN"), ("tc_ichorcna", "TC ichorCNA"),
              ("ploidy_purecn", "Ploidy PureCN"), ("ploidy_ichorcna", "Ploidy ichorCNA"), ("sex_purecn", "Sex PureCN")]
    items = []
    for key, label in labels:
        value = purity_ploidy.get(key)
        if value is None:
            continue
        items.append((label, f"{value:.2f}" if isinstance(value, float) else str(value)))
    return items


def read_summary_value(item, wildcards):
    path = item["file"].format(sample=wildcards.sample, type=wildcards.type)
    file_format = item["format"]
    if file_format == "key_value":
        with open(path) as f:
            for line in f:
                if line.startswith(item["key"]):
                    return line[len(item["key"]):].strip()
        raise ValueError(f"key {item['key']!r} not found in {path}")

    if file_format in ("tsv", "csv"):
        with open(path, newline="") as f:
            row = next(csv.DictReader(f, delimiter="\t" if file_format == "tsv" else ","), None)
    elif file_format == "picard":
        with open(path) as f:
            lines = [line.rstrip("\n") for line in f if line.strip() and not line.startswith("#")]
        row = dict(zip(lines[0].split("\t"), lines[1].split("\t"))) if len(lines) >= 2 else None
    else:
        raise ValueError(f"unknown summary format {file_format!r} for {item['name']}")

    if row is None:
        raise ValueError(f"no data row in {path}")
    if item["column"] not in row:
        raise ValueError(f"column {item['column']!r} not found in {path}")
    return row[item["column"]].strip()


def format_summary_value(item, raw_value):
    """
    Return the value as shown in the report and the label of its class. Values
    that are not numbers are shown as they are, without a class.
    """
    try:
        number = float(raw_value)
    except ValueError:
        return raw_value or "NA", None
    if math.isnan(number):
        return "NA", None

    number *= item.get("scale", 1)
    decimals = item.get("decimals")
    value = f"{number:.{decimals}f}" if decimals is not None else f"{number:g}"
    value += item.get("unit", "")

    class_label = None
    for value_class in item.get("classes", []):
        if "below" not in value_class or number < value_class["below"]:
            class_label = value_class["label"]
            break
    return value, class_label


def summary_sections(summary, wildcards):
    sections = {}
    for item in summary:
        value, class_label = format_summary_value(item, read_summary_value(item, wildcards))
        section = sections.setdefault(item.get("section", ""), [])
        section.append(dict(name=item["name"], value=value, class_label=class_label))
    return [dict(name=name, entries=entries) for name, entries in sections.items()]


def create_report(template_filename, json_filename, css_files, js_files,
                  show_table, extra_tables, tc, ploidy, tc_method, wildcards, wide_plot_width,
                  default_simulate_purity, default_absolute_copy_number,
                  default_gene_focus, default_show_all_datapoints, purity_ploidy=None,
                  default_show_somatic_variants=False, summary=None):
    with open(template_filename) as f:
        template = Template(source=f.read())

    with open(json_filename) as f:
        json_string = f.read()

    css_string = ""
    for css_filename in css_files:
        with open(css_filename) as f:
            css_string += f.read()

    js_string = ""
    for js_filename in js_files:
        with open(js_filename) as f:
            js_string += f.read()

    return template.render(
        dict(
            json=json_string,
            css=css_string,
            js=js_string,
            extra_tables=extra_tables,
            summary=summary_sections(summary, wildcards) if summary else [],
            metadata=dict(
                date=time.strftime("%Y-%m-%d %H:%M", time.localtime()),
                sample=get_sample_name(wildcards),
                show_table=show_table,
                tc=tc,
                ploidy=ploidy,
                purity_ploidy=purity_ploidy_items(purity_ploidy),
                tc_method=tc_method,
                wide_plot_width=wide_plot_width,
                default_simulate_purity=default_simulate_purity,
                default_absolute_copy_number=default_absolute_copy_number,
                default_gene_focus=default_gene_focus,
                default_show_all_datapoints=default_show_all_datapoints,
                default_show_somatic_variants=default_show_somatic_variants,
            ),
        ))


def main():
    log = Path(snakemake.log[0])

    logfile = open(log, "w")
    sys.stdout = sys.stderr = logfile

    json_filename = snakemake.input.json
    html_template = Path(snakemake.input.html_template)
    html_filename = snakemake.output.html
    extra_tables_def = snakemake.params.extra_tables

    js_files = []
    if "js_files" in snakemake.input.keys():
        js_files = snakemake.input.js_files

    css_files = []
    if "css_files" in snakemake.input.keys():
        css_files = snakemake.input.css_files

    extra_tables = [parse_table(t) for t in extra_tables_def]

    report = create_report(
        html_template,
        json_filename,
        css_files,
        js_files,
        snakemake.params.include_table,
        extra_tables,
        snakemake.params.tc,
        snakemake.params.ploidy,
        snakemake.params.tc_method,
        snakemake.wildcards,
        snakemake.params.wide_plot_width,
        snakemake.params.default_simulate_purity,
        snakemake.params.default_absolute_copy_number,
        snakemake.params.default_gene_focus,
        snakemake.params.default_show_all_datapoints,
        # Pipelines that override this rule's params without purity_ploidy still work
        getattr(snakemake.params, "purity_ploidy", None),
        getattr(snakemake.params, "default_show_somatic_variants", False),
        getattr(snakemake.params, "summary", None),
    )

    with open(html_filename, "w") as f:
        f.write(report)


if __name__ == "__main__":
    main()
