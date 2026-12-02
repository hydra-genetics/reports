from collections import defaultdict
from dataclasses import dataclass
import os
import sys
import tempfile
from typing import Any, Dict, List, Tuple
import unittest

TEST_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPT_DIR = os.path.abspath(os.path.join(TEST_DIR, "../../workflow/scripts"))
sys.path.insert(0, SCRIPT_DIR)

from merge_cnv_json import (  # noqa
    CNV,
    filter_chr_cnvs,
    merge_cnv_dicts,
    get_cnvs,
    merge_cnv_calls,
    sort_cnvs,
    evaluate_filter_condition,
    passes_table_filter,
    classify_cnv,
    expand_contig_patterns,
    get_somatic_variants,
    parse_cancer_genes,
    vep_alleles,
    DEFAULT_SOMATIC_EXCLUDE_CONSEQUENCES,
)


class TestCNV(unittest.TestCase):
    def test_membership(self):
        cnv = CNV(
            caller="cnvkit",
            chromosome="chr1",
            start=100,
            length=100,
            type="COPY_NORMAL",
            genes=[],
            cn=2,
            baf=0.5,
            passed_filter=True,
        )

        cnv_collection = [
            CNV(
                caller="cnvkit",
                chromosome="chr1",
                start=100,
                length=100,
                type="COPY_NORMAL",
                genes=[],
                cn=2,
                baf=0.5,
            ),
        ]

        assert cnv in cnv_collection


class TestMergeCnvJson(unittest.TestCase):
    def test_cnv_filter(self):
        """
        The reason for this test was an issue where the filter for
        the results table behaved weirdly in that segments that
        should have shown up in the filtered table did not.
        """

        @dataclass
        class TestCase:
            name: str
            input: Dict[str, List[CNV]]
            expected_names: List[str]
            expected_lens: Dict[str, int]
            expected_filter: Dict[str, List[bool]]

        testcases = [
            # These are the segments that the test is simulating.
            #
            # In this case the first cnvkit segment should not pass the
            # filter. The second cnvkit segment should pass since it's a
            # duplication, and the GATK segment should also pass since it
            # overlaps the cnvkit segment that does pass.
            #
            # n: copy normal, ^: duplication
            #
            # cnvkit:          nnnnnnnnnnnnnnnnnnnnnnnnn     ^^^^^^^^^^^       nnnn
            # gatk:    nnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnn
            # chr1:   ________________________________________________________________________
            TestCase(
                name="table filter bug",
                input={
                    "cnvkit": [
                        CNV(
                            caller="cnvkit",
                            chromosome="chr1",
                            genes="gene1",
                            start=1000,
                            length=2500,
                            type="COPY_NORMAL",
                            cn=2,
                            baf=0.5,
                        ),
                        CNV(
                            caller="cnvkit",
                            chromosome="chr1",
                            genes="gene2",
                            start=4000,
                            length=1000,
                            type="DUP",
                            cn=9,
                            baf=0.5,
                        ),
                        CNV(
                            caller="cnvkit",
                            chromosome="chr1",
                            genes="gene3",
                            start=5800,
                            length=400,
                            type="COPY_NORMAL",
                            cn=2,
                            baf=0.6,
                        ),
                    ],
                    "gatk": [
                        CNV(
                            caller="gatk",
                            chromosome="chr1",
                            genes=["gene1", "gene2", "gene3"],
                            start=10,
                            length=7190,
                            type="COPY_NORMAL",
                            cn=2,
                            baf=0.6,
                        )
                    ],
                },
                expected_lens={"cnvkit": 3, "gatk": 1},
                expected_names=["cnvkit", "gatk"],
                expected_filter={"cnvkit": [False, True, False], "gatk": [True]},
            ),
            TestCase(
                name="example from real report",
                input={
                    "cnvkit": [
                        CNV(
                            caller="cnvkit",
                            chromosome="chr16",
                            genes=["gene1"],
                            start=132_309,
                            length=3_598_391,
                            type="DEL",
                            cn=1.41,
                            baf=0.5,
                        ),
                        CNV(
                            caller="cnvkit",
                            chromosome="chr16",
                            genes=["gene2"],
                            start=3_731_199,
                            length=31_683_311,
                            type="COPY_NORMAL",
                            cn=1.85,
                            baf=0.5,
                        ),
                        CNV(
                            caller="cnvkit",
                            chromosome="chr16",
                            genes=["gene3"],
                            start=66_483_605,
                            length=4_031_951,
                            type="DEL",
                            cn=1.28,
                            baf=0.5,
                        ),
                        CNV(
                            caller="cnvkit",
                            chromosome="chr16",
                            genes=["gene4"],
                            start=87_570_960,
                            length=2_524_518,
                            type="DEL",
                            cn=1.20,
                            baf=0.5,
                        ),
                    ],
                    "gatk": [
                        CNV(
                            caller="gatk",
                            chromosome="chr16",
                            genes=["gene1", "gene2", "gene3", "gene4"],
                            start=132_060,
                            length=89_963_668,
                            type="COPY_NORMAL",
                            cn=0.99,
                            baf=0.5,
                        )
                    ],
                },
                expected_names=["cnvkit", "gatk"],
                expected_lens={"cnvkit": 4, "gatk": 1},
                expected_filter={"cnvkit": [True, False, True, True], "gatk": [True]},
            ),
        ]

        for case in testcases:
            filtered_cnvs = {}
            for caller, cnvs in case.input.items():
                f = list(filter(lambda x: x.type != "COPY_NORMAL", cnvs))
                if len(f) > 0:
                    filtered_cnvs[caller] = f

            m = filter_chr_cnvs(
                unfiltered_cnvs=case.input,
                filtered_cnvs=filtered_cnvs,
            )

            assert list(m.keys()) == case.expected_names

            for caller, cnvs in m.items():
                assert len(cnvs) == case.expected_lens[caller]
                for cnv, expected_filter in zip(cnvs, case.expected_filter[caller]):
                    assert cnv.passed_filter == expected_filter

    def test_get_cnvs_baf_zero_is_missing_not_a_real_measurement(self):
        # Regression test for two real-world cases: a genuinely measured,
        # strongly-skewed BAF can be negative (e.g. from a misestimated TC)
        # and must still clamp to a real 0.0 — but a raw BAF of EXACTLY 0
        # (Jumble's permanent placeholder, or a CNVkit call with too few
        # PROBES to compute a meaningful BAF) must become None/missing
        # instead, so it isn't mistaken for a real "fully skewed" measurement.
        vcf_content = """##fileformat=VCFv4.2
##contig=<ID=chr3>
##contig=<ID=chr8>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="x">
##INFO=<ID=END,Number=1,Type=Integer,Description="x">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="x">
##INFO=<ID=CALLER,Number=1,Type=String,Description="x">
##INFO=<ID=CORR_CN,Number=1,Type=Float,Description="x">
##INFO=<ID=BAF,Number=1,Type=Float,Description="x">
##INFO=<ID=Genes,Number=.,Type=String,Description="x">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr3\t10077950\t.\tN\t<COPY_NORMAL>\t.\t.\tGenes=GENEX;SVTYPE=COPY_NORMAL;END=10191669;SVLEN=113720;CALLER=cnvkit;CORR_CN=2.21;BAF=-0.448501
chr8\t43475717\t.\tN\t<DUP>\t.\t.\tGenes=GENEY;SVTYPE=DUP;END=43930141;SVLEN=454425;CALLER=cnvkit;CORR_CN=8.67;BAF=0.0
"""
        with tempfile.NamedTemporaryFile(mode="w", suffix=".vcf", delete=False) as f:
            f.write(vcf_content)
            vcf_path = f.name

        try:
            cnvs = get_cnvs(vcf_path)
            all_cnvs = [cnv for callers in cnvs.values() for cnv_list in callers.values() for cnv in cnv_list]
            by_start = {cnv.start: cnv for cnv in all_cnvs}

            # Real, strongly-skewed (negative) measurement -> clamped to a real 0.0.
            assert by_start[10077950].baf == 0.0
            # Raw exact 0.0 -> treated as missing, not a real measurement.
            assert by_start[43475717].baf is None
        finally:
            os.remove(vcf_path)

    def test_get_cnvs_allowed_types(self):
        # A VCF annotated against a single, purpose-specific gene list (e.g.
        # an amplification-only gene bed) should tag every gene it reports
        # with the configured allowed_types, so a later consumer can tell
        # this gene was only ever vouched for in that context - without this,
        # a gene like EGFR shows up on any overlapping call regardless of
        # that call's actual classified type (see merge_cnv_calls below).
        vcf_content = """##fileformat=VCFv4.2
##contig=<ID=chr7>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="x">
##INFO=<ID=END,Number=1,Type=Integer,Description="x">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="x">
##INFO=<ID=CALLER,Number=1,Type=String,Description="x">
##INFO=<ID=CORR_CN,Number=1,Type=Float,Description="x">
##INFO=<ID=BAF,Number=1,Type=Float,Description="x">
##INFO=<ID=Genes,Number=.,Type=String,Description="x">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr7\t55086950\t.\tN\t<DEL>\t.\t.\tGenes=EGFR;SVTYPE=DEL;END=55273330;SVLEN=186380;CALLER=cnvkit;CORR_CN=0.8;BAF=0.0
"""
        with tempfile.NamedTemporaryFile(mode="w", suffix=".vcf", delete=False) as f:
            f.write(vcf_content)
            vcf_path = f.name

        try:
            restricted = get_cnvs(vcf_path, allowed_types=["amplification"])
            unrestricted = get_cnvs(vcf_path)

            r_cnv = restricted["chr7"]["cnvkit"][0]
            u_cnv = unrestricted["chr7"]["cnvkit"][0]

            assert r_cnv.genes == ["EGFR"]
            assert r_cnv.gene_allowed_types == {"EGFR": ["amplification"]}
            # Unconfigured (today's default, other pipelines' current behavior)
            # stays unrestricted - no entry at all for the gene.
            assert u_cnv.gene_allowed_types == {}
        finally:
            os.remove(vcf_path)

    def test_evaluate_filter_condition_leaf_operators(self):
        cnv = CNV(
            caller="cnvkit",
            chromosome="chr1",
            genes=["gene1"],
            start=100,
            length=1000,
            type="DUP",
            cn=8.0,
            baf=0.45,
        )

        assert evaluate_filter_condition(cnv, {"field": "adjusted_cn", "operator": ">=", "value": 6.0})
        assert not evaluate_filter_condition(cnv, {"field": "adjusted_cn", "operator": "<", "value": 6.0})
        assert evaluate_filter_condition(cnv, {"field": "baf", "operator": "<", "value": 0.5})
        assert evaluate_filter_condition(cnv, {"field": "caller", "operator": "=", "value": "cnvkit"})
        assert not evaluate_filter_condition(cnv, {"field": "caller", "operator": "=", "value": "Jumble"})
        assert evaluate_filter_condition(cnv, {"field": "caller", "operator": "!=", "value": "Jumble"})
        # A field with no value (e.g. an extra field never extracted for this
        # pipeline, or a genuinely missing length) is always False.
        cnv_missing_length = CNV(
            caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=None,
            type="DUP", cn=8.0, baf=0.45,
        )
        assert not evaluate_filter_condition(cnv_missing_length, {"field": "length", "operator": ">", "value": 0})

    def test_evaluate_filter_condition_combinators(self):
        cnv = CNV(
            caller="Jumble", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="DEL", cn=1.9, baf=0.0,
        )
        condition = {
            "all_of": [
                {"field": "adjusted_cn", "operator": ">", "value": 1.4},
                {
                    "any_of": [
                        {"all_of": [
                            {"field": "baf", "operator": ">", "value": 0.3},
                            {"field": "baf", "operator": "<", "value": 0.7},
                        ]},
                        {"field": "caller", "operator": "=", "value": "Jumble"},
                    ]
                },
            ]
        }
        # Here baf=0.0 is a real, definite (non-missing) value that fails the
        # range check outright, so this exercises normal two-valued any_of -
        # the caller="Jumble" branch is what makes it true, distinct from the
        # three-valued "unknown propagates" behavior covered below.
        assert evaluate_filter_condition(cnv, condition)
        assert evaluate_filter_condition(cnv, {"not": {"field": "caller", "operator": "=", "value": "cnvkit"}})
        assert not evaluate_filter_condition(cnv, {"not": {"field": "caller", "operator": "=", "value": "Jumble"}})

    def test_evaluate_filter_condition_missing_field_is_unknown_not_false(self):
        # A field with no data (e.g. a caller that never measured BAF for this
        # segment - baf=None, not 0.0) is "unknown", not False. This matters
        # for `not`: not(unknown) must stay unknown rather than flip to True.
        # A naive two-valued evaluator would otherwise say "not BAF-in-neutral-
        # range" is satisfied just because BAF wasn't measured at all - for
        # *any* caller with missing BAF, not only Jumble.
        cnv = CNV(
            caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="DEL", cn=1.9, baf=None,
        )
        baf_in_neutral_range = {
            "all_of": [
                {"field": "baf", "operator": ">", "value": 0.3},
                {"field": "baf", "operator": "<", "value": 0.7},
            ]
        }
        assert evaluate_filter_condition(cnv, baf_in_neutral_range) is None
        assert evaluate_filter_condition(cnv, {"not": baf_in_neutral_range}) is None

        # "Unknown" mixed into any_of/all_of alongside definite conditions
        # still doesn't produce a definite True classification.
        config = {
            "loh": {
                "all_of": [
                    {"field": "adjusted_cn", "operator": ">=", "value": 1.4},
                    {"field": "adjusted_cn", "operator": "<=", "value": 2.5},
                    {"not": baf_in_neutral_range},
                ]
            }
        }
        assert classify_cnv(cnv, config) is None
        assert not passes_table_filter(cnv, config)

    def test_evaluate_filter_condition_default_substitutes_for_missing_field(self):
        # A leaf may set `default` to opt out of the "missing field is
        # unknown" behavior above, substituting a value instead - only
        # appropriate when a missing value has an obvious neutral stand-in
        # (e.g. no co-located small variant means no elevated-AF signal to
        # worry about, so a missing Twist_AF should read the same as 0).
        cnv = CNV(
            caller="Jumble", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="AMP", cn=8.0, baf=None, extra={},
        )
        twist_af_leaf = {"field": "Twist_AF", "operator": "<=", "value": 0.15, "default": 0}

        # Missing entirely (never extracted for this pipeline, or no
        # co-located variant): default kicks in, leaf resolves definitively.
        assert evaluate_filter_condition(cnv, twist_af_leaf) is True

        # Without `default`, the exact same missing field is unknown, not
        # False - this is the pre-existing behavior `default` opts out of.
        assert evaluate_filter_condition(
            cnv, {"field": "Twist_AF", "operator": "<=", "value": 0.15}
        ) is None

        # A group combining a real value with a missing-but-defaulted field
        # still resolves to a definite match, instead of getting stuck
        # unresolved the way it would without `default` (see the docstring's
        # "amplification" example in docs/cnv_report.md).
        amplification = {
            "all_of": [
                {"field": "adjusted_cn", "operator": ">=", "value": 6.0},
                twist_af_leaf,
            ]
        }
        assert classify_cnv(cnv, {"amplification": amplification}) == "amplification"

        # `default` is only a fallback for missing data - a present value
        # still fails the check normally.
        cnv_with_high_af = CNV(
            caller="Jumble", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="AMP", cn=8.0, baf=None, extra={"Twist_AF": 0.9},
        )
        assert not evaluate_filter_condition(cnv_with_high_af, twist_af_leaf)

    def test_passes_table_filter_group_selection_and_opt_in(self):
        amp_cnv = CNV(
            caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="DUP", cn=8.0, baf=0.5,
        )
        loss_cnv = CNV(
            caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="DEL", cn=1.0, baf=0.5,
        )
        config = {
            "amplification": {"all_of": [{"field": "adjusted_cn", "operator": ">=", "value": 6.0}]},
            "loss": {"all_of": [{"field": "adjusted_cn", "operator": "<=", "value": 1.4}]},
        }
        assert passes_table_filter(amp_cnv, config)
        assert passes_table_filter(loss_cnv, config)
        # No config at all -> nothing to filter by, never "passes".
        assert not passes_table_filter(amp_cnv, {})
        assert not passes_table_filter(amp_cnv, None)

    def test_passes_table_filter_generic_extra_field(self):
        # Field names are entirely config-driven — not tied to any specific
        # pipeline's naming (e.g. twist_solid's "Twist_AF"). Here a made-up
        # "cohort_frequency" field demonstrates the mechanism is general.
        cnv = CNV(
            caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="DUP", cn=8.0, baf=0.5, extra={"cohort_frequency": 0.02},
        )
        config = {
            "amplification": {
                "all_of": [
                    {"field": "adjusted_cn", "operator": ">=", "value": 6.0},
                    {"field": "cohort_frequency", "operator": "<=", "value": 0.15},
                ]
            }
        }
        assert passes_table_filter(cnv, config)

        cnv_common_artifact = CNV(
            caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=1000,
            type="DUP", cn=8.0, baf=0.5, extra={"cohort_frequency": 0.5},
        )
        assert not passes_table_filter(cnv_common_artifact, config)

    def test_passes_table_filter_real_world_loh_criteria(self):
        # Mirrors twist_solid's real LOH hard-filter criteria (translated to
        # the structured format), and the exact MCPH1 bug-report scenario:
        # all three callers should be excluded. No caller-specific escape
        # clause is needed here - Jumble's BAF is genuinely missing (None,
        # post safe_baf fix) rather than a comparable 0.0, and three-valued
        # logic keeps "unknown BAF" from spuriously satisfying not(...).
        config = {
            "loss": {
                "all_of": [
                    {"not": {"all_of": [
                        {"field": "artifact_af", "operator": ">", "value": 0.15},
                        {"field": "length", "operator": "<", "value": 10_000_000},
                    ]}},
                    {"not": {"any_of": [
                        {"all_of": [
                            {"field": "adjusted_cn", "operator": ">", "value": 1.4},
                            {"all_of": [
                                {"field": "baf", "operator": ">", "value": 0.3},
                                {"field": "baf", "operator": "<", "value": 0.7},
                            ]},
                        ]},
                        {"field": "adjusted_cn", "operator": ">", "value": 2.5},
                    ]}},
                ]
            }
        }

        for caller, cn, baf in [("jumble", 1.97, None), ("cnvkit", 1.85, 0.346), ("gatk", 1.87, 0.448)]:
            cnv = CNV(
                caller=caller, chromosome="chr1", genes=["MCPH1"], start=100, length=1000,
                type="DEL", cn=cn, baf=baf, extra={"artifact_af": 0.01},
            )
            assert not passes_table_filter(cnv, config), f"{caller} should NOT pass the loss filter"

    def test_classify_cnv_arbitrary_named_groups_in_order(self):
        # table_filter_config isn't limited to exactly "amplification"/"loss" —
        # any number of named groups are supported, matched in definition
        # order (first match wins).
        config = {
            "amplification": {"all_of": [{"field": "adjusted_cn", "operator": ">=", "value": 6.0}]},
            "duplication": {"all_of": [
                {"field": "adjusted_cn", "operator": ">", "value": 2.5},
                {"field": "adjusted_cn", "operator": "<", "value": 6.0},
            ]},
            "deletion": {"all_of": [{"field": "adjusted_cn", "operator": "<=", "value": 1.4}]},
        }

        def cnv_with_cn(cn):
            return CNV(caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=1000, type="", cn=cn, baf=0.5)

        assert classify_cnv(cnv_with_cn(8.0), config) == "amplification"
        assert classify_cnv(cnv_with_cn(5.0), config) == "duplication"
        assert classify_cnv(cnv_with_cn(1.0), config) == "deletion"
        assert classify_cnv(cnv_with_cn(2.0), config) is None  # no group matches -> "copy neutral"

    def test_classify_cnv_filter_false_excludes_group_from_filter_only(self):
        # A group can be marked filter: false to only affect Type
        # classification, without making the row visible under the filter
        # toggle (passes_table_filter uses filter_only=True internally).
        config = {
            "amplification": {"all_of": [{"field": "adjusted_cn", "operator": ">=", "value": 6.0}]},
            "duplication": {
                "filter": False,
                "all_of": [
                    {"field": "adjusted_cn", "operator": ">", "value": 2.5},
                    {"field": "adjusted_cn", "operator": "<", "value": 6.0},
                ],
            },
        }
        cnv = CNV(caller="cnvkit", chromosome="chr1", genes=["gene1"], start=100, length=1000, type="", cn=5.0, baf=0.5)

        # Type classification (filter_only=False) still finds "duplication".
        assert classify_cnv(cnv, config, filter_only=False) == "duplication"
        # But it must not count toward the filter toggle.
        assert classify_cnv(cnv, config, filter_only=True) is None
        assert not passes_table_filter(cnv, config)

    def test_merge_cnv_dicts(self):
        @dataclass
        class TestCase:
            chromosomes: List[Tuple[str, int]]
            callers: List[Dict[str, str]]
            unfiltered_cnvs: List[List[CNV]]
            filtered_cnvs: List[List[CNV]]
            expected_cnvs: Dict[str, Any]

        testcases = [
            TestCase(
                chromosomes=[("chr1", 1000)],
                callers=[
                    {
                        "caller": "cnvkit",
                        "segments": [],
                        "ratios": [],
                    },
                ],
                unfiltered_cnvs=[
                    # File with amplifications
                    {
                        "chr1": {
                            "cnvkit": [
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene1"],
                                    start=100,
                                    length=100,
                                    type="DUP",
                                    cn=6,
                                    baf=0.3,
                                ),
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene2"],
                                    start=500,
                                    length=100,
                                    type="COPY_NORMAL",
                                    cn=2,
                                    baf=0.5,
                                ),
                            ],
                        },
                    },
                    # File with deletions
                    {
                        "chr1": {
                            "cnvkit": [
                                # This variant is present in the other file too,
                                # but we don't want duplicates in the final data.
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene2"],
                                    start=500,
                                    length=100,
                                    type="COPY_NORMAL",
                                    cn=2,
                                    baf=0.5,
                                ),
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene1"],
                                    start=200,
                                    length=100,
                                    type="COPY_NORMAL",
                                    cn=1,
                                    baf=0.5,
                                ),
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene2"],
                                    start=600,
                                    length=100,
                                    type="DEL",
                                    cn=1,
                                    baf=0.3,
                                ),
                            ],
                        },
                    },
                ],
                filtered_cnvs=[
                    # Filtered amplifications
                    {
                        "chr1": {
                            "cnvkit": [
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene1"],
                                    start=100,
                                    length=100,
                                    type="DUP",
                                    cn=6,
                                    baf=0.3,
                                ),
                            ],
                        },
                    },
                    # Filtered deletions
                    {
                        "chr1": {
                            "cnvkit": [
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene2"],
                                    start=600,
                                    length=100,
                                    type="DEL",
                                    cn=1,
                                    baf=0.3,
                                ),
                            ],
                        },
                    },
                ],
                expected_cnvs={
                    "chr1": {
                        "cnvkit": {
                            # All four calls should end up in the results...
                            "all_count": 4,
                            # ... and two of them should pass the filtering
                            "pass_filter_count": 2,
                        }
                    }
                },
            ),
            TestCase(
                chromosomes=[("chr1", 1000)],
                callers=[
                    {
                        "caller": "cnvkit",
                        "segments": [],
                        "ratios": [],
                    },
                ],
                unfiltered_cnvs=[
                    # File with amplifications
                    {
                        "chr1": {
                            "cnvkit": [
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene2"],
                                    start=500,
                                    length=100,
                                    type="COPY_NORMAL",
                                    cn=2,
                                    baf=1.3,
                                ),
                            ],
                        },
                    },
                    # File with deletions
                    {
                        "chr1": {
                            "cnvkit": [
                                # This variant is present in the other file too,
                                # but with annotated with a different gene.
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene3"],
                                    start=500,
                                    length=100,
                                    type="COPY_NORMAL",
                                    cn=2,
                                    baf=1.3,
                                ),
                            ],
                        },
                    },
                ],
                filtered_cnvs=[
                    # Filtered amplifications
                    defaultdict(lambda: defaultdict(list)),
                    # Filtered deletions
                    {
                        "chr1": {
                            "cnvkit": [
                                CNV(
                                    caller="cnvkit",
                                    chromosome="chr1",
                                    genes=["gene3"],
                                    start=500,
                                    length=100,
                                    type="COPY_NORMAL",
                                    cn=2,
                                    baf=1.3,
                                ),
                            ],
                        },
                    },
                ],
                expected_cnvs={
                    "chr1": {
                        "cnvkit": {
                            "all_count": 1,
                            "pass_filter_count": 1,
                            "genes": [["gene2", "gene3"]],
                        }
                    }
                },
            ),
        ]

        for case in testcases:
            d = merge_cnv_dicts(case.callers, [], [], [], case.chromosomes, case.filtered_cnvs, case.unfiltered_cnvs)

            for chromosome in case.expected_cnvs:
                chromosomedata = [x for x in d if x["chromosome"] == chromosome]
                assert len(chromosomedata) == 1

                for caller in case.expected_cnvs[chromosome]:
                    callerdata = [x for x in chromosomedata[0]["callers"] if x["name"] == caller]
                    assert len(callerdata) == 1

                    exp = case.expected_cnvs[chromosome][caller]

                    assert exp["all_count"] == len(callerdata[0]["cnvs"])
                    for i, c in enumerate(callerdata[0]["cnvs"]):
                        if "genes" not in exp:
                            continue
                        assert len(c.genes) == len(exp["genes"][i])
                        assert all([exp["genes"][i] for gene in c.genes])

                    n_pass_filter = sum(x.passed_filter for x in callerdata[0]["cnvs"])
                    assert n_pass_filter == exp["pass_filter_count"]

    def test_merge_cnv_calls(self):
        unfiltered_files = [
            os.path.join(
                TEST_DIR,
                "../integration/cnv_sv/svdb_query/sample1_T.pathology.svdb_query.annotate_cnv.cnv_amp_genes.vcf",
            ),
            os.path.join(
                TEST_DIR,
                "../integration/cnv_sv/svdb_query/sample1_T.pathology.svdb_query.annotate_cnv.cnv_loh_genes.vcf",
            ),
        ]
        filtered_files = [
            os.path.join(
                TEST_DIR,
                "../integration/cnv_sv/svdb_query/sample1_T.pathology.svdb_query.annotate_cnv.cnv_amp_genes.filter.cnv_hard_filter_amp.vcf",
            ),
            os.path.join(
                TEST_DIR,
                "../integration/cnv_sv/svdb_query/sample1_T.pathology.svdb_query.annotate_cnv.cnv_loh_genes.filter.cnv_hard_filter_loh.vcf",
            ),
        ]

        uf_cnv = []
        f_cnv = []
        for uf_file, f_file in zip(unfiltered_files, filtered_files):
            uf_cnv.append(get_cnvs(uf_file))
            f_cnv.append(get_cnvs(f_file))

        merged = merge_cnv_calls(uf_cnv, f_cnv)

        cnvkit_cnvs = [x for x in merged if x.caller == "cnvkit"]
        gatk_cnvs = [x for x in merged if x.caller == "gatk"]
        jumble_cnvs = [x for x in merged if x.caller == "jumble"]

        assert len(cnvkit_cnvs) == 7 + 1  # amp + loh
        assert len(gatk_cnvs) == 2
        assert len(jumble_cnvs) == 1

        assert sum(x.passed_filter for x in cnvkit_cnvs) == 4 + 1  # 3 amp + 1 del + 1 overlap with gatk
        assert sum(x.passed_filter for x in gatk_cnvs) == 1 + 1  # 1 amp + 1 for overlap with cnvkit
        assert sum(x.passed_filter for x in jumble_cnvs) == 1  # 1 amp

    def test_merge_cnv_calls_gene_allowed_types(self):
        # Regression test for the EGFR-shown-as-a-deletion bug: an
        # amplification-gene-list VCF and a LOH-gene-list VCF both describe
        # the exact same physical call (same caller/coords/cn, just
        # independently annotated), so merge_cnv_calls treats them as one
        # record and unions their genes - this checks that the per-gene
        # allowed_types provenance survives that union correctly rather than
        # being lost or incorrectly applied to the wrong gene.
        same_call_kwargs = dict(caller="cnvkit", chromosome="chr7", start=55086950, length=186380, type="DEL", cn=0.8, baf=None)

        amp_source = CNV(genes=["EGFR"], gene_allowed_types={"EGFR": ["amplification"]}, **same_call_kwargs)
        loh_source = CNV(genes=["TP53"], gene_allowed_types={"TP53": ["deletion", "loh"]}, **same_call_kwargs)

        # Simulate the real pipeline shape: both VCFs' CNVs for this call
        # passed through merge_cnv_calls together, as main() does via zip().
        merged = merge_cnv_calls(
            [{"chr7": {"cnvkit": [amp_source]}}, {"chr7": {"cnvkit": [loh_source]}}],
            [{"chr7": {"cnvkit": []}}, {"chr7": {"cnvkit": []}}],
        )

        assert len(merged) == 1
        result = merged[0]
        assert result.genes == ["EGFR", "TP53"]
        assert result.gene_allowed_types == {
            "EGFR": ["amplification"],
            "TP53": ["deletion", "loh"],
        }

    def test_merge_cnv_calls_gene_allowed_types_unrestricted_wins(self):
        # If the same gene is merged in from both a restricted source and an
        # unrestricted one, the gene must come out unrestricted overall - an
        # unrestricted source is vouching for the gene unconditionally, and
        # that shouldn't be clawed back just because a second, narrower
        # source also happens to mention the same gene.
        same_call_kwargs = dict(caller="cnvkit", chromosome="chr7", start=55086950, length=186380, type="DEL", cn=0.8, baf=None)

        restricted = CNV(genes=["EGFR"], gene_allowed_types={"EGFR": ["amplification"]}, **same_call_kwargs)
        unrestricted = CNV(genes=["EGFR"], gene_allowed_types={}, **same_call_kwargs)

        merged = merge_cnv_calls(
            [{"chr7": {"cnvkit": [restricted]}}, {"chr7": {"cnvkit": [unrestricted]}}],
            [{"chr7": {"cnvkit": []}}, {"chr7": {"cnvkit": []}}],
        )

        assert len(merged) == 1
        assert merged[0].genes == ["EGFR"]
        assert merged[0].gene_allowed_types == {}

    def test_cnv_sorting(self):
        """
        Make sure that numerical chromosome names are sorted properly.
        """
        cnvs = [
            CNV(caller="cnvkit", chromosome="chr10", genes=[], start=100, length=200, cn=2, baf=0.5, type="COPY_NORMAL"),
            CNV(caller="cnvkit", chromosome="chr2", genes=[], start=500, length=200, cn=2, baf=0.5, type="COPY_NORMAL"),
            CNV(caller="cnvkit", chromosome="chr1", genes=[], start=500, length=200, cn=2, baf=0.5, type="COPY_NORMAL"),
            CNV(caller="cnvkit", chromosome="chr1", genes=[], start=100, length=200, cn=2, baf=0.5, type="COPY_NORMAL"),
            CNV(caller="cnvkit", chromosome="chrM", genes=[], start=100, length=200, cn=2, baf=0.5, type="COPY_NORMAL"),
        ]

        sorted_cnvs = sort_cnvs(cnvs)

        assert len(sorted_cnvs) == len(cnvs)
        assert sorted_cnvs[0] == cnvs[3]
        assert sorted_cnvs[1] == cnvs[2]
        assert sorted_cnvs[2] == cnvs[1]
        assert sorted_cnvs[3] == cnvs[0]
        assert sorted_cnvs[4] == cnvs[4]


class TestExpandContigPatterns(unittest.TestCase):
    def setUp(self):
        contigs = [
            ("chr1", 248956422),
            ("chr2", 242193529),
            ("chrM", 16569),
            ("chrEBV", 171823),
            ("chr1_KI270706v1_random", 175055),
            ("chrUn_KI270302v1", 2274),
            ("MAP2K3_chr17_22578583_22605165", 26583),
            ("KCNJ18_chr17_22629421_22688415", 58995),
            ("KMT2C_chr7_152241005_152435863", 194859),
        ]
        fd, self.fai_path = tempfile.mkstemp()
        with os.fdopen(fd, "w") as f:
            for chrom, length in contigs:
                f.write(f"{chrom}\t{length}\t0\t0\t0\n")

    def tearDown(self):
        os.remove(self.fai_path)

    def test_no_patterns_returns_empty(self):
        assert expand_contig_patterns(self.fai_path, []) == []

    def test_literal_and_regex_patterns(self):
        patterns = [
            "chrM",
            ".*_random",
            "chrUn_.*",
            "chrEBV",
            "MAP2K3_chr17_22578583_22605165",
            "KCNJ18_chr17_22629421_22688415",
            "KMT2C_.*",
        ]

        matched = expand_contig_patterns(self.fai_path, patterns)

        # Matches are normalized (chr-prefixed) so they compare equal to
        # parse_fai()'s own normalized chrom names later on.
        assert matched == sorted([
            "chrM",
            "chr1_KI270706v1_random",
            "chrUn_KI270302v1",
            "chrEBV",
            "chrMAP2K3_chr17_22578583_22605165",
            "chrKCNJ18_chr17_22629421_22688415",
            "chrKMT2C_chr7_152241005_152435863",
        ])
        # Real chromosomes are never matched by any of the patterns above.
        assert "chr1" not in matched
        assert "chr2" not in matched

    def test_pattern_matching_nothing_is_ignored(self):
        matched = expand_contig_patterns(self.fai_path, ["chrDoesNotExist"])
        assert matched == []


class TestGetSomaticVariants(unittest.TestCase):
    csq_format = "Allele|Consequence|SYMBOL|HGVSc|HGVSp|CANONICAL"

    def setUp(self):
        records = [
            # Canonical transcript is the second entry, and should be picked.
            ("chr17", 7577120, "C", "T", 0.42,
             "T|missense_variant|TP53|NM_1.1:c.100C>T|NP_1.1:p.Arg34Gln|,"
             "T|missense_variant|TP53|NM_000546.6:c.818G>A|NP_000537.3:p.Arg273His|YES"),
            # Below the default minimum AF.
            ("chr17", 7578000, "G", "A", 0.03, "A|missense_variant|TP53|NM_000546.6:c.700C>T|NP_000537.3:p.Arg233Cys|YES"),
            # Synonymous only, left out by default.
            ("chr7", 55249071, "C", "T", 0.30, "T|synonymous_variant|EGFR|NM_005228.5:c.2361G>A|NP_005219.2:p.Gln787%3D|YES"),
            # Splice variant without a protein change, falls back to HGVSc. Not a highlighted gene.
            ("chr7", 55250000, "G", "A", 0.10, "A|splice_region_variant&intron_variant|GENEX|NM_9.1:c.10+3G>A||YES"),
            # Non-coding only, left out by the default list.
            ("chr7", 55260000, "C", "T", 0.25, "T|intron_variant|EGFR|NM_005228.5:c.2500+50C>T||YES"),
            ("chr7", 55270000, "C", "T", 0.25, "T|3_prime_UTR_variant|EGFR|NM_005228.5:c.*20C>T||YES"),
            # Skipped chromosome.
            ("chrM", 100, "A", "G", 0.90, "G|missense_variant|MT-ND1|c.1A>G|p.Met1Val|YES"),
        ]
        lines = [
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr7>",
            "##contig=<ID=chr17>",
            "##contig=<ID=chrM>",
            f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Ensembl VEP. Format: {self.csq_format}">',
            '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1",
        ]
        for chrom, pos, ref, alt, af, csq in records:
            lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tCSQ={csq}\tAF\t{af}")
        with tempfile.NamedTemporaryFile(mode="w", suffix=".vcf", delete=False) as f:
            f.write("\n".join(lines) + "\n")
            self.vcf_path = f.name
        self.highlighted_genes = {"TP53", "EGFR"}

    def tearDown(self):
        os.remove(self.vcf_path)

    def test_default_filters(self):
        variants = get_somatic_variants(
            self.vcf_path, skip=["chrM"], exclude_consequences=DEFAULT_SOMATIC_EXCLUDE_CONSEQUENCES,
            highlighted_genes=self.highlighted_genes
        )
        for v in variants:
            v["af"] = round(v["af"], 3)
        assert variants == [
            dict(chromosome="chr17", pos=7577120, gene="TP53", change="p.Arg273His", af=0.42, highlighted_gene=True),
            dict(chromosome="chr7", pos=55250000, gene="GENEX", change="c.10+3G>A", af=0.1, highlighted_gene=False),
        ]

    def test_min_af_and_no_consequence_filter(self):
        variants = get_somatic_variants(self.vcf_path, skip=["chrM"], min_af=0.02, highlighted_genes=self.highlighted_genes)
        by_pos = {v["pos"]: v for v in variants}
        assert 7578000 in by_pos
        assert by_pos[55249071]["change"] == "p.Gln787="
        assert 55260000 in by_pos
        assert 55270000 in by_pos

    def test_merge_cnv_dicts_adds_somatic_variants(self):
        chromosomes = [("chr7", 1000), ("chr17", 1000)]
        variants = get_somatic_variants(self.vcf_path, skip=["chrM"], highlighted_genes=self.highlighted_genes)

        with_variants = merge_cnv_dicts([], [], [], [], chromosomes, [], [], somatic_variants=variants)
        by_chrom = {d["chromosome"]: d for d in with_variants}
        assert [v["pos"] for v in by_chrom["chr17"]["somatic_variants"]] == [7577120]
        assert "chromosome" not in by_chrom["chr17"]["somatic_variants"][0]

        # Without a somatic VCF the key is absent, so the report hides its controls.
        without_variants = merge_cnv_dicts([], [], [], [], chromosomes, [], [])
        assert all("somatic_variants" not in d for d in without_variants)

    def test_merge_cnv_dicts_flags_missing_highlighted_genes(self):
        chromosomes = [("chr7", 1000), ("chr17", 1000)]
        annotations = [[("chr17", 7570000, 7590000, "TP53")]]
        with_genes = merge_cnv_dicts([], [], annotations, [], chromosomes, [], [], somatic_variants=[])
        without_genes = merge_cnv_dicts([], [], [], [], chromosomes, [], [], somatic_variants=[])
        assert with_genes[0]["has_highlighted_genes"] is True
        assert without_genes[0]["has_highlighted_genes"] is False


def write_vcf(lines):
    with tempfile.NamedTemporaryFile(mode="w", suffix=".vcf", delete=False) as f:
        f.write("\n".join(lines) + "\n")
        return f.name


VCF_HEADER = [
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr1>",
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Ensembl VEP. Format: Allele|Consequence|SYMBOL|HGVSc|HGVSp|CANONICAL">',
    '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">',
]


class TestSomaticVariantAlleles(unittest.TestCase):
    def test_vep_alleles(self):
        assert vep_alleles("C", ["T", "G"]) == ["T", "G"]
        assert vep_alleles("CA", ["C"]) == ["-"]
        assert vep_alleles("C", ["CTT"]) == ["TT"]
        assert vep_alleles("CA", ["C", "CAA"]) == ["-", "AA"]
        assert vep_alleles("CA", ["CT", "CG"]) == ["CT", "CG"]

    def test_multiallelic_af_follows_its_allele(self):
        vcf_path = write_vcf(VCF_HEADER + [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1_T",
            "chr1\t100\t.\tC\tT,G\t.\tPASS\t"
            "CSQ=G|missense_variant|GENEA|c.1C>G|p.Pro1Ala|YES,T|stop_gained|GENEA|c.1C>T|p.Pro1Ter|YES"
            "\tAF\t0.02,0.30",
        ])
        try:
            variants = get_somatic_variants(vcf_path)
            assert [(v["change"], round(v["af"], 2)) for v in variants] == [("p.Pro1Ala", 0.3)]
        finally:
            os.remove(vcf_path)

    def test_tumor_sample_selected_by_name(self):
        vcf_path = write_vcf(VCF_HEADER + [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1_N\ts1_T",
            "chr1\t100\t.\tC\tT\t.\tPASS\tCSQ=T|missense_variant|GENEA|c.1C>T|p.Pro1Ser|YES\tAF\t0.0\t0.40",
        ])
        try:
            variants = get_somatic_variants(vcf_path, sample_name="s1_T")
            assert [round(v["af"], 2) for v in variants] == [0.4]
            # An unknown sample name falls back to INFO/AF, here absent, instead of failing
            assert get_somatic_variants(vcf_path, sample_name="s2_T") == []
        finally:
            os.remove(vcf_path)

    def test_missing_format_af_falls_back_to_info_af(self):
        header = VCF_HEADER + ['##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">']
        vcf_path = write_vcf(header + [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1_T",
            "chr1\t100\t.\tC\tT\t.\tPASS\tAF=0.3;CSQ=T|missense_variant|GENEA|c.1C>T|p.Pro1Ser|YES\tAF\t.",
        ])
        try:
            variants = get_somatic_variants(vcf_path, sample_name="s1_T")
            assert [round(v["af"], 2) for v in variants] == [0.3]
        finally:
            os.remove(vcf_path)

    def test_consequences_of_all_transcripts_are_used_for_filtering(self):
        vcf_path = write_vcf(VCF_HEADER + [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1_T",
            # Canonical transcript intronic, other transcript missense: kept, canonical change shown
            "chr1\t100\t.\tC\tT\t.\tPASS\t"
            "CSQ=T|intron_variant|GENEA|c.10+50C>T||YES,T|missense_variant|GENEA|c.1C>T|p.Pro1Ser|\tAF\t0.40",
            # All transcripts intronic: left out
            "chr1\t200\t.\tC\tT\t.\tPASS\t"
            "CSQ=T|intron_variant|GENEA|c.10+150C>T||YES,T|intron_variant|GENEA|c.20+150C>T||\tAF\t0.40",
        ])
        try:
            variants = get_somatic_variants(vcf_path, exclude_consequences=DEFAULT_SOMATIC_EXCLUDE_CONSEQUENCES)
            assert [(v["pos"], v["change"]) for v in variants] == [(100, "c.10+50C>T")]
        finally:
            os.remove(vcf_path)

    def test_multiallelic_mnv_and_unmatched_alleles(self):
        vcf_path = write_vcf(VCF_HEADER + [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1_T",
            # Same-length MNVs keep their first base in the CSQ Allele field
            "chr1\t100\t.\tCA\tCT,CG\t.\tPASS\t"
            "CSQ=CT|missense_variant|GENEA|c.2A>T|p.Lys1Met|YES,CG|missense_variant|GENEA|c.2A>G|p.Lys1Arg|YES"
            "\tAF\t0.30,0.20",
            # Second ALT has no CSQ annotation: left out rather than shown blank
            "chr1\t200\t.\tC\tT,G\t.\tPASS\tCSQ=T|missense_variant|GENEA|c.5C>T|p.Ala2Val|YES\tAF\t0.30,0.20",
        ])
        try:
            variants = get_somatic_variants(vcf_path)
            assert [(v["pos"], v["change"]) for v in variants] == [
                (100, "p.Lys1Met"), (100, "p.Lys1Arg"), (200, "p.Ala2Val")
            ]
        finally:
            os.remove(vcf_path)


class TestParseCancerGenes(unittest.TestCase):
    def test_membership_without_color_and_simple_color(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as f:
            f.write("Gene,Role,Simple_Color\nGENEA,OG,#ff0000\nGENEB,TSG,\n")
            csv_path = f.name
        try:
            genes = parse_cancer_genes(csv_path)
            assert genes["GENEA"] == {"color": "#ff0000", "role": "OG"}
            assert genes["GENEB"] == {"color": None, "role": "TSG"}
        finally:
            os.remove(csv_path)
