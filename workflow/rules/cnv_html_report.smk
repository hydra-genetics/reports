__author__ = "Niklas Mähler, Jonas Almlöf"
__copyright__ = "Copyright 2023, Niklas Mähler, Jonas Almlöf"
__email__ = "niklas.mahler@regionvasterbotten.se, jonas.almlof@scilifelab.uu.se"
__license__ = "GPL-3"


rule cnv_html_report:
    input:
        json="reports/cnv_html_report/{sample}_{type}.{tc_method}.merged.json",
        html_template=ancient(workflow.source_path("../templates/cnv_html_report/index.html")),
        js_files=[
            ancient(workflow.source_path("../templates/assets/js/d3.v7.min.js")),
            ancient(workflow.source_path("../templates/cnv_html_report/01-chromosome-plot.js")),
            ancient(workflow.source_path("../templates/cnv_html_report/02-genome-plot.js")),
            ancient(workflow.source_path("../templates/cnv_html_report/03-results-table.js")),
            ancient(workflow.source_path("../templates/cnv_html_report/04-window-summary.js")),
            ancient(workflow.source_path("../templates/cnv_html_report/05-main.js")),
        ],
        css_files=[
            ancient(workflow.source_path("../templates/assets/css/icons.css")),
            ancient(workflow.source_path("../templates/cnv_html_report/style.css")),
        ],
        tc_file=get_tc_file,
        ploidy_file=get_ploidy_file,
        ichorcna_file=get_ichorcna_file,
        extra_table_files=[t["path"] for t in config.get("cnv_html_report", {}).get("extra_tables", [])],
        summary_files=get_cnv_report_summary_files,
    output:
        html=temp("reports/cnv_html_report/{sample}_{type}.{tc_method}.cnv_report.html"),
    params:
        include_table=config.get("cnv_html_report", {}).get("show_table", True),
        extra_tables=config.get("cnv_html_report", {}).get("extra_tables", []),
        summary=cnv_report_summary,
        tc=get_tc,
        ploidy=get_ploidy,
        purity_ploidy=get_purity_ploidy,
        tc_method=lambda wildcards: wildcards.tc_method,
        include_cytobands=config.get("cnv_html_report", {}).get("cytobands", False),
        wide_plot_width=config.get("cnv_html_report", {}).get("wide_plot_width", False),
        default_simulate_purity=config.get("cnv_html_report", {}).get("default_simulate_purity", False),
        default_absolute_copy_number=config.get("cnv_html_report", {}).get("default_absolute_copy_number", False),
        default_gene_focus=config.get("cnv_html_report", {}).get("default_gene_focus", False),
        default_show_all_datapoints=config.get("cnv_html_report", {}).get("default_show_all_datapoints", False),
        default_show_somatic_variants=config.get("cnv_html_report", {}).get("default_show_somatic_variants", False),
    log:
        "reports/cnv_html_report/{sample}_{type}.{tc_method}.cnv_report.html.log",
    benchmark:
        repeat(
            "reports/cnv_html_report/{sample}_{type}.{tc_method}.cnv_report.html.benchmark.tsv",
            config.get("cnv_html_report", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("cnv_html_report", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("cnv_html_report", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("cnv_html_report", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("cnv_html_report", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("cnv_html_report", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("cnv_html_report", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("cnv_html_report", {}).get("container", config["default_container"])
    message:
        "{rule}: Compile a CNV HTML report for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/cnv_html_report.py"


rule cnv_json:
    input:
        ratios=get_cnv_ratios,
        segments=get_cnv_segments,
        annotations=config.get("merge_cnv_json", {}).get("annotations", []),
    output:
        json=temp("reports/cnv_html_report/{sample}_{type}.{caller}.{tc_method}.json"),
    params:
        skip_chromosomes=config.get("reference", {}).get("skip_chrs"),
        csv_field_size_limit=config.get("cnv_json", {}).get("csv_field_size_limit", 100000000),
    log:
        "reports/cnv_html_report/{sample}_{type}.{caller}.{tc_method}.json.log",
    benchmark:
        repeat(
            "reports/cnv_html_report/{sample}_{type}.{caller}.{tc_method}.json.benchmark.tsv",
            config.get("cnv_json", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("cnv_json", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("cnv_json", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("cnv_json", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("cnv_json", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("cnv_json", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("cnv_json", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("cnv_json", {}).get("container", config["default_container"])
    message:
        "{rule}: Create JSON representation for CNV results from {wildcards.caller} "
        "for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/cnv_json.py"


rule merge_cnv_json:
    input:
        json=get_json_for_merge_cnv_json,
        fai=config.get("reference", {}).get("fai", ""),
        annotation_bed=config.get("merge_cnv_json", {}).get("annotations", []),
        germline_vcf=get_germline_vcf,
        somatic_vcf=get_somatic_vcf,
        cnv_vcfs=get_unfiltered_cnv_vcf,
        cytobands=lambda wildcards: config.get("merge_cnv_json", {}).get("cytobands", []),
        ref_genes=lambda wildcards: config.get("merge_cnv_json", {}).get("ref_genes", []),
        cancer_genes=get_cancer_genes,
        table_filter_config=lambda wildcards: config.get("merge_cnv_json", {}).get("table_filter_config", ""),
    output:
        json=temp("reports/cnv_html_report/{sample}_{type}.{tc_method}.merged.json"),
    params:
        skip_chromosomes=config.get("reference", {}).get("skip_chrs", []),
        skip_contigs=config.get("reference", {}).get("skip_contigs", []),
        cytobands=config.get("cnv_html_report", {}).get("cytobands", False),
        allowed_gene_types=config.get("merge_cnv_json", {}).get("unfiltered_cnv_vcfs_allowed_types", []),
        somatic_min_af=config.get("merge_cnv_json", {}).get("somatic_min_af", 0.05),
        somatic_exclude_consequences=config.get("merge_cnv_json", {}).get("somatic_exclude_consequences", None),
    log:
        "reports/cnv_html_report/{sample}_{type}.{tc_method}.merged.json.log",
    benchmark:
        repeat(
            "reports/cnv_html_report/{sample}_{type}.{tc_method}.merged.json.benchmark.tsv",
            config.get("merge_cnv_json", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("merge_cnv_json", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("merge_cnv_json", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("merge_cnv_json", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("merge_cnv_json", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("merge_cnv_json", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("merge_cnv_json", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("merge_cnv_json", {}).get("container", config["default_container"])
    message:
        "{rule}: Merge CNV JSON data for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/merge_cnv_json.py"
