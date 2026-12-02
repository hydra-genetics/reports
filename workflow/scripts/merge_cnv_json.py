from collections import defaultdict
from dataclasses import dataclass, field
import csv
import json
import math
from pathlib import Path
import pysam
import re
import sys
from typing import Dict, List, Union
import statistics
import gzip
import base64
import yaml


@dataclass
class CNV:
    caller: str
    chromosome: str
    genes: list
    start: int
    length: int
    type: str
    cn: Union[float, None]
    baf: Union[float, None]
    # Additional, pipeline-configurable VCF INFO fields (e.g. an artifact-database
    # frequency annotation) — which fields to extract is driven entirely by config
    # (merge_cnv_json.extra_info_fields), so this module never hardcodes a
    # pipeline-specific field name like twist_solid's "Twist_AF".
    extra: dict = field(default_factory=dict)
    passed_filter: bool = False
    # Maps a gene name (as it appears in `genes`) to the list of
    # table_filter_config group names it's allowed to be shown on, if the VCF
    # it was annotated from configured one (merge_cnv_json.
    # unfiltered_cnv_vcfs_allowed_types) - absent/empty means unrestricted.
    # A gene can end up with no entry here even though `genes` came from a
    # source with configured allowed_types, if the same gene was also merged
    # in from an unrestricted source - that's deliberately permissive, since
    # any source vouching for the gene unconditionally is enough.
    gene_allowed_types: dict = field(default_factory=dict)

    def end(self):
        return self.start + self.length - 1

    def overlaps(self, other):
        return self.chromosome == other.chromosome and (
            # overlaps in the beginning, or self contained in other
            (self.start >= other.start and self.start <= other.end())
            or
            # overlaps at the end, or self contained in other
            (self.end() >= other.start and self.end() <= other.end())
            or
            # other is contained in self
            (other.start >= self.start and other.end() <= self.end())
        )

    def __hash__(self):
        return hash(f"{self.caller}_{self.chromosome}:{self.start}-{self.end()}_{self.cn:.2f}")

    def __eq__(self, other):
        return hash(self) == hash(other)


def normalize_chrom(chrom: str) -> str:
    """Ensure chromosome name starts with 'chr' exactly once."""
    c = str(chrom)
    while c.startswith("chr"):
        c = c[3:]
    return f"chr{c}"


def parse_fai(filename, skip=None):
    with open(filename) as f:
        for line in f:
            chrom, length = line.strip().split()[:2]
            chrom = normalize_chrom(chrom)
            if skip is not None and chrom in skip:
                continue
            yield chrom, int(length)


def expand_contig_patterns(fasta_index_file, patterns):
    """Match regex contig patterns (e.g. '.*_random') against the real contig
    names in the .fai file, returning the concrete names that matched.

    parse_fai()'s own `skip` only does exact-string matching, so patterns need
    expanding into literal names first before being used to filter anything.
    Patterns are matched against the raw (un-normalized) .fai contig names -
    some patterns (e.g. gene-name-prefixed contigs with no "chr") only match
    the file's literal spelling, not parse_fai()'s "chr"-prefixed form - but
    each match is normalized before being returned, so the result is still
    safe to compare against parse_fai()'s normalized chrom names downstream.
    """
    if not patterns:
        return []
    with open(fasta_index_file) as f:
        raw_contigs = [line.split("\t")[0] for line in f]
    matched = set()
    for pattern in patterns:
        for contig in raw_contigs:
            if re.match(pattern, contig):
                matched.add(normalize_chrom(contig))
    return sorted(matched)


def annotation_parser():
    parsed_annotations = set()

    def parse_annotation_bed(filename, skip=None):
        with open(filename) as f:
            for line in f:
                chrom, start, end, name = line.strip().split()[:4]
                chrom = normalize_chrom(chrom)
                if skip is not None and chrom in skip:
                    continue
                if (name, chrom, start, end) in parsed_annotations:
                    print(f"Warning: duplicate annotation {name} {chrom}:{start}-{end}", file=sys.stderr)
                    print(f"Warning: skipping {name} {chrom}:{start}-{end} in {filename}", file=sys.stderr)
                    continue
                parsed_annotations.add((name, chrom, start, end))
                yield chrom, int(start), int(end), name

    return parse_annotation_bed


def parse_cytobands(filename, cytoband_colors, cytoband_centromere="acen", skip=None):
    cytobands = defaultdict(list)
    with open(filename) as f:
        for line in f:
            chrom, start, end, name, giemsa = line.strip().split()
            chrom = normalize_chrom(chrom)
            if skip is not None and chrom in skip:
                continue
            cytobands[chrom].append(
                {
                    "name": name,
                    "start": int(start),
                    "end": int(end),
                    "direction": "none",
                    "giemsa": giemsa,
                    "color": cytoband_colors.get(giemsa, "#ff0000"),
                }
            )

    for k, v in cytobands.items():
        cytobands[k] = sorted(v, key=lambda x: x["start"])
        centromere_index = [i for i, x in enumerate(cytobands[k]) if x["giemsa"] == cytoband_centromere]

        if len(centromere_index) > 0 and len(centromere_index) != 2:
            print(
                f"error: chromosome {k} does not have 0 or 2 centromere bands, " f"found {len(centromere_index)}", file=sys.stderr
            )
            sys.exit(1)
        elif len(centromere_index) == 0:
            continue

        cytobands[k][centromere_index[0]]["direction"] = "right"
        cytobands[k][centromere_index[1]]["direction"] = "left"

    return cytobands


def parse_ref_genes(filename, skip=None):
    """Parse UCSC refGene.txt format to create a gene search index.

    Args:
        filename: Path to refGene.txt file
        skip: Set of chromosomes to skip

    Returns:
        Dict mapping gene names to {chrom, start, end}
    """
    if not filename:
        return {}

    genes = defaultdict(lambda: {"chrom": None, "start": float("inf"), "end": float("-inf")})

    print(f"DEBUG: Opening ref_genes file: {filename}", file=sys.stderr)

    with open(filename) as f:
        # Standard UCSC refGene.txt format (tab-separated):
        # With bin column: 0:bin, 1:name, 2:chrom, 4:txStart, 5:txEnd, 12:name2
        # Without bin column: 0:name, 1:chrom, 3:txStart, 4:txEnd, 11:name2

        line_count = 0
        for line in f:
            line_count += 1
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 12:
                # Try fallback to any whitespace split if tabs aren't working as expected
                parts = line.strip().split()
                if len(parts) < 12:
                    continue

            # Detect layout
            if parts[0].isdigit() and len(parts) >= 13:
                # Likely has bin column: 0:bin, 1:name, 2:chrom, 4:txStart, 5:txEnd, 12:name2
                chrom_idx = 2
                start_idx = 4
                end_idx = 5
                name_idx = 12
            elif parts[1].startswith("chr") or parts[1].isdigit() or parts[1].startswith(("X", "Y", "M")):
                # Likely no bin column: 0:name, 1:chrom, 3:txStart, 4:txEnd, 11:name2
                chrom_idx = 1
                start_idx = 3
                end_idx = 4
                name_idx = 11
            else:
                # Fallback to defaults
                chrom_idx = 2
                start_idx = 4
                end_idx = 5
                name_idx = 12

            # Skip header row if present
            if parts[start_idx] == "txStart" or parts[chrom_idx] == "chrom":
                continue

            if name_idx >= len(parts):
                continue

            chrom = normalize_chrom(parts[chrom_idx])
            if skip is not None and chrom in skip:
                continue

            try:
                txStart = int(parts[start_idx])
                txEnd = int(parts[end_idx])
                name = parts[name_idx]

                if not name:
                    continue

                # Update gene extent (merge overlapping transcripts)
                if genes[name]["chrom"] is None:
                    genes[name]["chrom"] = chrom

                # Only merge if on same chromosome
                if genes[name]["chrom"] == chrom:
                    genes[name]["start"] = min(genes[name]["start"], txStart)
                    genes[name]["end"] = max(genes[name]["end"], txEnd)
            except Exception as e:
                # Log first few errors to help debugging, but don't crash the whole script
                if line_count < 20:
                    print(f"DEBUG: Error parsing line {line_count}: {e}. Row content: {parts[:6]}...", file=sys.stderr)
                continue

    # Convert to standard dict and cleanup
    results = {k: v for k, v in genes.items() if v["chrom"] is not None}
    print(f"Parsed {len(results)} genes from {filename} into search index", file=sys.stderr)
    return results


def parse_cancer_genes(filename):
    """Parse common oncogene/TSG CSV format to create a color mapping.

    Args:
        filename: Path to CSV file

    Returns:
        Dict mapping gene names to {color, role}; color is None if the row has none
    """
    if not filename:
        return {}

    genes = {}
    print(f"DEBUG: Opening cancer_genes file: {filename}", file=sys.stderr)

    with open(filename) as f:
        reader = csv.DictReader(f)
        for row in reader:
            if not row:
                continue

            # Use 'Gene' or the first column if 'Gene' is missing
            name = row.get("Gene", "").strip()
            if not name and reader.fieldnames:
                name = row.get(reader.fieldnames[0], "").strip()

            if not name:
                continue

            color = (row.get("Color") or row.get("Simple_Color") or "").strip() or None
            role = row.get("Role", "").strip() or None

            genes[name] = {
                "color": color,
                "role": role
            }

    print(f"Parsed {len(genes)} genes from {filename} into color mapping", file=sys.stderr)
    return genes


def get_baf(vcf_filename: Union[str, bytes, Path], skip=None) -> List[tuple]:
    if skip is None:
        skip = []
    vcf = pysam.VariantFile(str(vcf_filename))
    variants = []
    # Fetch all records once since fetch() might be expensive or stateful
    records = list(vcf.fetch())
    found_any = False
    for sample in vcf.header.samples:
        vaf_count = 0
        for record in records:
            # Try BAF, then VAF, then AF from INFO
            baf = None
            if "BAF" in record.info:
                baf = record.info["BAF"]
            elif "VAF" in record.info:
                baf = record.info["VAF"]
            elif "AF" in record.info:
                baf = record.info["AF"]

            if baf is None:
                # Check sample
                s = record.samples[sample]
                if "BAF" in s:
                    baf = s["BAF"]
                elif "VAF" in s:
                    baf = s["VAF"]
                elif "AF" in s:
                    baf = s["AF"]
                elif "AD" in s and "DP" in s:
                    ad = s["AD"]
                    dp = s["DP"]
                    if ad and dp and dp > 0 and len(ad) >= 2:
                        baf = ad[1] / dp

            if baf is not None:
                chrom = normalize_chrom(record.chrom)
                if skip is not None and chrom in skip:
                    continue
                if isinstance(baf, (list, tuple)):
                    for bb in baf:
                        if bb is not None:
                            clamped_bb = max(0.0, min(1.0, float(bb)))
                            variants.append((chrom, record.pos, clamped_bb))
                else:
                    clamped_baf = max(0.0, min(1.0, float(baf)))
                    variants.append((chrom, record.pos, clamped_baf))
                vaf_count += 1

        if vaf_count > 0:
            found_any = True
            break  # Found data for a sample

    vcf.close()
    return variants


# Consequences left out of the somatic variant markers by default: synonymous
# and non-coding variants, which would otherwise dominate WGS data.
DEFAULT_SOMATIC_EXCLUDE_CONSEQUENCES = [
    "synonymous_variant",
    "intron_variant",
    "intergenic_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "non_coding_transcript_variant",
    "regulatory_region_variant",
    "TF_binding_site_variant",
]


def get_csq_fields(vcf: pysam.VariantFile) -> List[str]:
    """Return the field names of the VEP CSQ annotation, or an empty list if absent."""
    if "CSQ" not in vcf.header.info:
        return []
    description = vcf.header.info["CSQ"].description
    if "Format: " not in description:
        return []
    return description.split("Format: ")[1].strip().strip('"').split("|")


def vep_alleles(ref, alts):
    """
    Return the allele strings VEP writes in the CSQ Allele field, one per ALT.
    When an ALT differs in length from REF, VEP drops the first base if it is
    shared by REF and all ALTs, and writes an empty allele as "-".
    """
    alleles = [ref] + list(alts)
    if any(len(a) != len(ref) for a in alts) and len({a[0] for a in alleles}) == 1:
        return [a[1:] or "-" for a in alts]
    return list(alts)


def as_af_list(value):
    """Return an AF value from pysam as a list, one value per ALT."""
    if value is None:
        return []
    return list(value) if isinstance(value, (list, tuple)) else [value]


def pick_csq_entry(entries):
    """Pick the canonical transcript annotation if there is one, otherwise the first one."""
    if not entries:
        return {}
    for entry in entries:
        if entry.get("CANONICAL") == "YES":
            return entry
    return entries[0]


def short_hgvs(hgvs: str) -> str:
    """Strip the transcript/protein id from an HGVS string, e.g. NP_1.2:p.Tyr86Asn -> p.Tyr86Asn."""
    if not hgvs:
        return ""
    return hgvs.split(":", 1)[-1].replace("%3D", "=")


def get_somatic_variants(
    vcf_filename, skip=None, min_af=0.05, exclude_consequences=None, highlighted_genes=None, sample_name=None
) -> List[dict]:
    """
    Read VEP-annotated small variants to show as markers in the chromosome
    plot, one per ALT allele. Variants with an allele frequency below min_af,
    and variants where every consequence is in exclude_consequences, are left
    out. Each variant is flagged with whether its gene is one of the
    highlighted genes from the annotation BED files. The allele frequency is read from the sample named sample_name, or
    from the only sample in a single-sample VCF, with INFO/AF as fallback.
    ALT alleles without a matching CSQ annotation are left out.
    """
    skip = skip or []
    exclude_consequences = set(exclude_consequences or [])
    highlighted_genes = highlighted_genes or set()
    vcf = pysam.VariantFile(str(vcf_filename))
    csq_fields = get_csq_fields(vcf)
    samples = list(vcf.header.samples)
    if sample_name in samples:
        sample = sample_name
    elif len(samples) == 1:
        sample = samples[0]
    elif len(samples) == 0:
        sample = None
    else:
        print(
            f"Warning: sample {sample_name} not found among {samples} in {vcf_filename}, "
            "using INFO/AF for the somatic variants",
            file=sys.stderr,
        )
        sample = None

    variants = []
    for record in vcf.fetch():
        chrom = normalize_chrom(record.chrom)
        if chrom in skip:
            continue

        afs = []
        if sample is not None and "AF" in record.samples[sample]:
            afs = as_af_list(record.samples[sample]["AF"])
        # A FORMAT/AF written as "." is read as (None,), treat it as missing
        if all(a is None for a in afs) and "AF" in record.info:
            afs = as_af_list(record.info["AF"])

        csq_entries = [dict(zip(csq_fields, e.split("|"))) for e in record.info.get("CSQ", [])] if csq_fields else []
        alts = record.alts or ()
        for alt_index, allele in enumerate(vep_alleles(record.ref, alts)):
            af = afs[alt_index] if alt_index < len(afs) else None
            if af is None or af < min_af:
                continue

            allele_entries = [e for e in csq_entries if e.get("Allele") == allele]
            if not allele_entries and len(alts) == 1:
                allele_entries = csq_entries
            if not allele_entries:
                continue

            # Filter on the consequences of all transcripts, display the canonical one
            consequences = {c for e in allele_entries for c in e.get("Consequence", "").split("&") if c}
            if consequences and consequences <= exclude_consequences:
                continue
            csq = pick_csq_entry(allele_entries)

            gene = csq.get("SYMBOL", "")
            variants.append(
                dict(
                    chromosome=chrom,
                    pos=record.pos,
                    gene=gene,
                    change=short_hgvs(csq.get("HGVSp", "")) or short_hgvs(csq.get("HGVSc", "")),
                    af=float(af),
                    highlighted_gene=gene in highlighted_genes,
                )
            )

    vcf.close()
    return variants


def get_cnvs(vcf_filename, skip=None, extra_info_fields=None, allowed_types=None) -> Dict[str, Dict[str, List[CNV]]]:
    cnvs = defaultdict(lambda: defaultdict(list))
    vcf = pysam.VariantFile(vcf_filename)
    extra_info_fields = extra_info_fields or []

    def safe_baf(v):
        if v is None:
            return None
        if isinstance(v, (list, tuple)):
            v = v[0]
        try:
            v = float(v)
        except (ValueError, TypeError):
            return None
        # A raw BAF of exactly 0 is a "no data" placeholder (e.g. Jumble never
        # computes a real per-segment BAF and always reports 0; other callers
        # can also report 0 for segments with too few informative SNPs) —
        # treat it as missing. This must run before the negative-value clamp
        # below, since a genuinely measured, strongly-skewed BAF (e.g. from a
        # misestimated TC) can legitimately be negative and should still
        # clamp to a real 0.0, not be conflated with a missing value.
        if v == 0.0:
            return None
        return max(0.0, min(1.0, v))

    def safe_value(v):
        if v is None:
            return None
        if isinstance(v, (list, tuple)):
            v = v[0]
        try:
            return float(v)
        except (ValueError, TypeError):
            return v

    for variant in vcf.fetch():
        chrom = normalize_chrom(variant.chrom)
        if skip is not None and chrom in skip:
            continue
        caller = variant.info.get("CALLER")
        if caller is None:
            raise KeyError("could not find caller information for variant, has the vcf been annotated?")
        genes = variant.info.get("Genes")
        if genes is None:
            continue
        if isinstance(genes, str):
            genes = [genes]
        genes = sorted(genes)
        cnv = CNV(
            caller,
            chrom,
            genes,
            variant.pos,
            variant.info.get("SVLEN"),
            variant.info.get("SVTYPE"),
            variant.info.get("CORR_CN"),
            safe_baf(variant.info.get("BAF")),
            extra={f: safe_value(variant.info.get(f)) for f in extra_info_fields},
            gene_allowed_types={g: list(allowed_types) for g in genes} if allowed_types else {},
        )
        cnvs[chrom][caller].append(cnv)
    return cnvs


def evaluate_filter_condition(cnv, condition):
    """
    Recursively evaluate a structured any_of/all_of/not/leaf filter condition
    against a CNV record, using three-valued logic: a leaf on a field with no
    data (e.g. a caller that never measured BAF for this segment) evaluates
    to None ("unknown") rather than False. This matters because a plain
    two-valued not(missing)=not(False)=True would otherwise turn "we don't
    know" into "definitely true" - e.g. a not(BAF-in-neutral-range) check
    would spuriously pass for a call with no BAF data at all, rather than
    correctly staying undetermined. classify_cnv/passes_table_filter only
    treat an exact True result as a match; None (like False) does not match.

    Leaf conditions are {field, operator, value}, where field is one of the
    fixed names "adjusted_cn" (mapped to cnv.cn, since there's no live
    baseline/purity concept server-side), "baf", "length", "caller", or any
    pipeline-configured name from merge_cnv_json.extra_info_fields (looked up
    in cnv.extra). A leaf may set "default" to a value used in place of
    missing data instead of returning None - e.g. a caller that only reports
    a co-located variant's AF when one exists can set default=0 on that leaf,
    so "no matching variant" is treated as "no evidence of a problem" rather
    than blocking classification entirely (see config_table_filter.yaml's
    Twist_AF leaves).
    """
    if "any_of" in condition:
        results = [evaluate_filter_condition(cnv, c) for c in condition["any_of"]]
        if any(r is True for r in results):
            return True
        if any(r is None for r in results):
            return None
        return False
    if "all_of" in condition:
        results = [evaluate_filter_condition(cnv, c) for c in condition["all_of"]]
        if any(r is False for r in results):
            return False
        if any(r is None for r in results):
            return None
        return True
    if "not" in condition:
        result = evaluate_filter_condition(cnv, condition["not"])
        return None if result is None else not result

    field_name = condition["field"]
    operator = condition["operator"]
    value = condition["value"]

    field_map = {
        "adjusted_cn": cnv.cn,
        "baf": cnv.baf,
        "length": cnv.length,
        "caller": cnv.caller,
    }
    cnv_value = field_map[field_name] if field_name in field_map else cnv.extra.get(field_name)
    if cnv_value is None:
        if "default" not in condition:
            return None
        cnv_value = condition["default"]

    if operator == "=":
        return cnv_value == value
    if operator == "!=":
        return cnv_value != value
    if operator == ">":
        return cnv_value > value
    if operator == "<":
        return cnv_value < value
    if operator == ">=":
        return cnv_value >= value
    if operator == "<=":
        return cnv_value <= value
    raise ValueError(f"Unknown operator: {operator}")


def classify_cnv(cnv, table_filter_config, filter_only=False):
    """
    Return the name of the first group in table_filter_config (in definition
    order) whose condition matches this CNV, or None if none match. A group
    may set `filter: false` to be used for classification only, excluded from
    filter_only lookups (used to decide the table's filter-toggle inclusion,
    as opposed to Type classification, which considers every group).
    """
    if not table_filter_config:
        return None
    if cnv.cn is None:
        return None
    for name, condition in table_filter_config.items():
        if filter_only and condition.get("filter") is False:
            continue
        if evaluate_filter_condition(cnv, condition):
            return name
    return None


def passes_table_filter(cnv, table_filter_config):
    """
    Decide whether a CNV passes the structured table_filter_config, i.e.
    matches any group not marked `filter: false`.
    """
    return classify_cnv(cnv, table_filter_config, filter_only=True) is not None


def filter_chr_cnvs(unfiltered_cnvs: Dict[str, List[CNV]], filtered_cnvs: Dict[str, List[CNV]]) -> Dict[str, List[Dict]]:
    if len(unfiltered_cnvs) == 0:
        return {}
    callers = sorted(list(unfiltered_cnvs.keys()))
    first_caller = callers[0]
    rest_callers = callers[1:]

    # Keep track of added CNVs (and filter status) on a chromosome to avoid duplicates
    added_cnvs = {}

    for cnv1 in unfiltered_cnvs[first_caller]:
        pass_filter = False

        if cnv1 in filtered_cnvs.get(first_caller, []):
            # The CNV is part of the filtered set, so all overlapping
            # CNVs should pass the filter.
            pass_filter = True

        cnv_group = [cnv1]
        for caller2 in rest_callers:
            for cnv2 in unfiltered_cnvs[caller2]:
                if cnv1.overlaps(cnv2):
                    # Add overlapping CNVs from other callers
                    cnv_group.append(cnv2)

                    if cnv2 in filtered_cnvs.get(caller2, []):
                        # If the overlapping CNV is part of the filtered
                        # set, the whole group should pass the filter.
                        pass_filter = True

        for c in cnv_group:
            # Track CNV filter status.
            # If a CNV that was previously set to not pass the filter,
            # but later passes due to another comparison, then update
            # the filter status.
            if c not in added_cnvs or pass_filter:
                added_cnvs[c] = pass_filter

    cnvs = defaultdict(list)
    for c, pass_filter in added_cnvs.items():
        c.passed_filter = pass_filter
        cnvs[c.caller].append(c)
    return cnvs


def sort_cnvs(cnvs: List[CNV]) -> List[CNV]:
    def cnv_key_func(x):
        chrom_id = x.chromosome
        if x.chromosome.startswith("chr"):
            chrom_id = x.chromosome[3:]
        if chrom_id.isdigit():
            chrom_id = f"{int(chrom_id):0>5}"
        return [chrom_id, x.start]

    return sorted(cnvs, key=cnv_key_func)


def merge_cnv_calls(unfiltered_cnvs, filtered_cnvs):
    cnvs = []
    # Iterate over the filtered and unfiltered CNVs and pair them according to overlap.
    for uf_cnvs, f_cnvs in zip(unfiltered_cnvs, filtered_cnvs):
        for chrom in uf_cnvs.keys():
            merged_cnvs = filter_chr_cnvs(uf_cnvs[chrom], f_cnvs[chrom])
            for caller, m_cnvs in merged_cnvs.items():
                for c in m_cnvs:
                    if c not in cnvs:
                        cnvs.append(c)
                    else:
                        # If it already exists, make sure that it represents
                        # all genes and that the filtering status is updated
                        added_cnv = cnvs.pop(cnvs.index(c))
                        merged_genes = set(added_cnv.genes) | set(c.genes)
                        merged_allowed_types = {}
                        for gene in merged_genes:
                            # A source whose gene list includes this gene but has no
                            # entry for it in gene_allowed_types is vouching for it
                            # unconditionally - if either source does that, the gene
                            # is unrestricted overall, regardless of what the other
                            # source's restriction said (see CNV.gene_allowed_types).
                            added_restriction = added_cnv.gene_allowed_types.get(gene) if gene in added_cnv.genes else None
                            c_restriction = c.gene_allowed_types.get(gene) if gene in c.genes else None
                            unrestricted = (
                                (gene in added_cnv.genes and added_restriction is None)
                                or (gene in c.genes and c_restriction is None)
                            )
                            if unrestricted:
                                continue
                            merged_allowed_types[gene] = sorted(set(added_restriction or []) | set(c_restriction or []))
                        added_cnv.genes = sorted(merged_genes)
                        added_cnv.gene_allowed_types = merged_allowed_types
                        added_cnv.passed_filter = added_cnv.passed_filter or c.passed_filter
                        cnvs.append(added_cnv)
    return sort_cnvs(cnvs)


def merge_cnv_dicts(
    dicts, baf, annotations, cytobands, chromosomes,
    filtered_cnvs, unfiltered_cnvs, gene_index=None, cancer_genes=None, table_filter_config=None,
    somatic_variants=None
):
    callers = list(map(lambda x: x["caller"], dicts))
    caller_labels = dict(
        cnvkit="cnvkit",
        gatk="GATK",
        jumble="jumble",
    )
    cnvs = {}
    for chrom, chrom_length in chromosomes:
        cnvs[chrom] = dict(
            chromosome=chrom,
            label=chrom,
            length=chrom_length,
            baf=[],
            annotations=[],
            callers={c: dict(name=c, label=caller_labels.get(c, c), ratios=[], segments=[], cnvs=[]) for c in callers},
        )

    highlighted_genes_by_chrom = {}

    for a in annotations:
        for item in a:
            chrom = item[0]
            start = item[1]
            end = item[2]
            name = item[3]

            if chrom not in highlighted_genes_by_chrom:
                highlighted_genes_by_chrom[chrom] = set()
            highlighted_genes_by_chrom[chrom].add(name)

            color = None
            role = None
            # Role is only used together with a colour in the report
            if cancer_genes and name in cancer_genes and cancer_genes[name].get("color"):
                color = cancer_genes[name].get("color")
                role = cancer_genes[name].get("role")

            if chrom in cnvs:
                cnvs[chrom]["annotations"].append(
                    dict(
                        start=start,
                        end=end,
                        name=name,
                        color=color,
                        role=role,
                        is_cancer_gene=False,
                        is_in_cancer_gene_list=(color is not None)
                    )
                )

    # Automatically add cancer genes from ref_genes index if not already in annotations
    if cancer_genes and gene_index:
        for gene_name, color_info in cancer_genes.items():
            if not color_info.get("color"):
                continue
            if gene_name in gene_index:
                g = gene_index[gene_name]
                chrom = g["chrom"]

                if chrom not in highlighted_genes_by_chrom:
                    highlighted_genes_by_chrom[chrom] = set()

                # Check if this gene was already added from a BED file on this chromosome
                if gene_name in highlighted_genes_by_chrom[chrom]:
                    continue

                if chrom in cnvs:
                    cnvs[chrom]["annotations"].append(
                        dict(
                            start=g["start"],
                            end=g["end"],
                            name=gene_name,
                            color=color_info.get("color"),
                            role=color_info.get("role"),
                            is_cancer_gene=True,
                            is_in_cancer_gene_list=True
                        )

                    )
                    highlighted_genes_by_chrom[chrom].add(gene_name)

    for c in cytobands:
        cnvs[c]["cytobands"] = cytobands[c]

    baf_is_binned = False
    if baf is not None:
        baf = list(baf)  # Consume generator

        # Add raw points directly
        for chrom, pos, val in baf:
            if chrom in cnvs:
                cnvs[chrom]["baf"].append({
                    "start": pos,
                    "end": pos,
                    "pos": pos,
                    "baf": val
                })

    # Only present when a somatic VCF was given, so the report can hide its
    # somatic variant controls when the feature is not in use.
    if somatic_variants is not None:
        for chrom_data in cnvs.values():
            chrom_data["somatic_variants"] = []
        for v in somatic_variants:
            if v["chromosome"] in cnvs:
                cnvs[v["chromosome"]]["somatic_variants"].append({k: val for k, val in v.items() if k != "chromosome"})

    for cnv in merge_cnv_calls(unfiltered_cnvs, filtered_cnvs):
        cnvs[cnv.chromosome]["callers"][cnv.caller]["cnvs"].append(cnv)

    for d in dicts:
        for r in sorted(d["ratios"], key=lambda x: x["start"]):
            chrom = normalize_chrom(r["chromosome"])
            if chrom not in cnvs:
                continue
            cnvs[chrom]["callers"][d["caller"]]["ratios"].append(
                dict(
                    start=r["start"],
                    end=r["end"],
                    log2=r["log2"],
                )
            )
        for s in sorted(d["segments"], key=lambda x: x["start"]):
            chrom = normalize_chrom(s["chromosome"])
            if chrom not in cnvs:
                continue
            cnvs[chrom]["callers"][d["caller"]]["segments"].append(
                dict(
                    start=s["start"],
                    end=s["end"],
                    log2=s["log2"],
                )
            )

    for v in cnvs.values():
        v["callers"] = list(v["callers"].values())

    # Attach metadata to first chromosome dictionary if available.
    # The frontend expects to find it in the first element of the chromosome array.
    if cnvs:
        first_chrom = next(iter(cnvs))
        if gene_index:
            cnvs[first_chrom]["gene_search_index"] = gene_index
        if table_filter_config:
            cnvs[first_chrom]["table_filter_config"] = table_filter_config
        if somatic_variants is not None:
            cnvs[first_chrom]["has_highlighted_genes"] = any(len(a) > 0 for a in annotations)

        # Collect binning info from all callers
        binned_callers = [d["caller"] for d in dicts if d.get("is_binned")]
        cnvs[first_chrom]["is_baf_binned"] = baf_is_binned
        cnvs[first_chrom]["is_log2_binned"] = len(binned_callers) > 0
        cnvs[first_chrom]["binned_callers"] = binned_callers

    return list(cnvs.values())


def main():
    log = Path(snakemake.log[0])

    logfile = open(log, "w")
    sys.stdout = sys.stderr = logfile

    annotation_beds = snakemake.input["annotation_bed"]
    fasta_index_file = snakemake.input["fai"]
    germline_vcf = snakemake.input["germline_vcf"]
    json_files = snakemake.input["json"]
    cnv_vcf_files = snakemake.input["cnv_vcfs"]
    cytoband_file = snakemake.input["cytobands"]
    ref_genes_file = snakemake.input.get("ref_genes", "")
    cancer_genes_file = snakemake.input.get("cancer_genes", "")
    table_filter_config_file = snakemake.input.get("table_filter_config", "")
    extra_info_fields = snakemake.config.get("merge_cnv_json", {}).get("extra_info_fields", [])
    # Per-cnv_vcfs-entry list of table_filter_config group names a gene
    # annotated from that VCF is allowed to be shown on (see
    # CNV.gene_allowed_types) - optional, and independent per VCF since each
    # entry in cnv_vcfs is typically annotated against a different,
    # purpose-specific gene list (e.g. one for amplification genes, one for
    # deletion/LOH genes). Missing/short list, or an empty sub-list, means
    # unrestricted, preserving today's behavior for pipelines that don't
    # configure this at all.
    allowed_gene_types = snakemake.params.get("allowed_gene_types", [])

    if len(germline_vcf) == 0:
        germline_vcf = None

    somatic_vcf = snakemake.input.get("somatic_vcf", [])
    if len(somatic_vcf) == 0:
        somatic_vcf = None
    somatic_min_af = snakemake.params.get("somatic_min_af", 0.05)
    somatic_exclude_consequences = snakemake.params.get("somatic_exclude_consequences")
    if somatic_exclude_consequences is None:
        somatic_exclude_consequences = DEFAULT_SOMATIC_EXCLUDE_CONSEQUENCES

    output_file = snakemake.output["json"]

    skip_chromosomes = snakemake.params["skip_chromosomes"]
    if skip_chromosomes:
        skip_chromosomes = [normalize_chrom(c) for c in skip_chromosomes]
    else:
        skip_chromosomes = []

    skip_contig_patterns = snakemake.params.get("skip_contigs", [])
    if skip_contig_patterns:
        skip_chromosomes = sorted(set(skip_chromosomes) | set(expand_contig_patterns(fasta_index_file, skip_contig_patterns)))

    show_cytobands = snakemake.params["cytobands"]

    cytoband_config = snakemake.config.get("merge_cnv_json", {}).get("cytoband_config", {}).get("colors", {})
    cytoband_centromere = "acen"
    cytoband_colors = {
        "gneg": cytoband_config.get("gneg", "#e3e3e3"),
        "gpos25": cytoband_config.get("gpos25", "#555555"),
        "gpos50": cytoband_config.get("gpos50", "#393939"),
        "gpos75": cytoband_config.get("gpos75", "#8e8e8e"),
        "gpos100": cytoband_config.get("gpos100", "#000000"),
        "acen": cytoband_config.get("acen", "#963232"),
        "gvar": cytoband_config.get("gvar", "#000000"),
        "stalk": cytoband_config.get("stalk", "#7f7f7f"),
    }

    cnv_dicts = []
    for fname in json_files:
        with open(fname) as f:
            cnv_dicts.append(json.load(f))

    fai = list(parse_fai(fasta_index_file, skip_chromosomes))
    baf = None
    if germline_vcf is not None:
        baf = get_baf(germline_vcf, skip_chromosomes)

    annot_parser = annotation_parser()
    annotations = []
    for filename in annotation_beds:
        annotations.append(list(annot_parser(filename, skip_chromosomes)))

    cytobands = []
    if cytoband_file and show_cytobands:
        cytobands = parse_cytobands(cytoband_file, cytoband_colors, cytoband_centromere, skip_chromosomes)

    # Parse gene index for comprehensive search
    gene_index = {}
    if ref_genes_file:
        gene_index = parse_ref_genes(ref_genes_file, skip_chromosomes)

    # Parse cancer gene coloring
    cancer_genes = {}
    if cancer_genes_file:
        cancer_genes = parse_cancer_genes(cancer_genes_file)

    somatic_variants = None
    if somatic_vcf is not None:
        highlighted_genes = {item[3] for a in annotations for item in a}
        somatic_variants = get_somatic_variants(
            somatic_vcf, skip_chromosomes, somatic_min_af, somatic_exclude_consequences, highlighted_genes,
            f"{snakemake.wildcards.sample}_{snakemake.wildcards.type}",
        )

    table_filter_config = {}
    if table_filter_config_file:
        with open(table_filter_config_file) as f:
            table_filter_config = yaml.safe_load(f) or {}

    unfiltered_cnv_vcfs = [
        get_cnvs(
            uf_vcf,
            skip_chromosomes,
            extra_info_fields,
            allowed_gene_types[i] if i < len(allowed_gene_types) else None,
        )
        for i, uf_vcf in enumerate(cnv_vcf_files)
    ]
    filtered_cnv_vcfs = [
        {
            chrom: {
                caller: [cnv for cnv in cnvs if passes_table_filter(cnv, table_filter_config)]
                for caller, cnvs in callers.items()
            }
            for chrom, callers in uf.items()
        }
        for uf in unfiltered_cnv_vcfs
    ]

    cnvs = merge_cnv_dicts(
        cnv_dicts, baf, annotations, cytobands, fai, filtered_cnv_vcfs,
        unfiltered_cnv_vcfs, gene_index, cancer_genes, table_filter_config, somatic_variants
    )

    with open(output_file, "w") as f:
        # Round all floats to 3 decimal places before serialization
        cnvs_rounded = round_floats(cnvs, precision=3)
        cnvs_optimized = remove_redundant_fields(cnvs_rounded)
        # Use compact separators to remove whitespace
        json_str = json.dumps(cnvs_optimized, default=vars, separators=(',', ':'))

        # Compress with gzip and encode as base64
        json_bytes = json_str.encode('utf-8')
        compressed = gzip.compress(json_bytes, compresslevel=9)
        base64_encoded = base64.b64encode(compressed).decode('ascii')

        # Write as compressed base64 string
        f.write(base64_encoded)


def round_floats(obj, precision=3):
    """Recursively round floats in nested structures to reduce JSON size."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return round(obj, precision)
    elif isinstance(obj, dict):
        return {k: round_floats(v, precision) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [round_floats(item, precision) for item in obj]
    elif hasattr(obj, "__dict__"):
        return {k: round_floats(v, precision) for k, v in vars(obj).items()}
    return obj


def remove_redundant_fields(obj):
    """Remove redundant fields to reduce JSON size."""
    if isinstance(obj, dict):
        # If both start/end exist and pos is just the midpoint, remove pos
        if 'start' in obj and 'end' in obj and 'pos' in obj:
            if obj['pos'] == (obj['start'] + obj['end']) // 2:
                obj = {k: v for k, v in obj.items() if k != 'pos'}
        return {k: remove_redundant_fields(v) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [remove_redundant_fields(item) for item in obj]
    return obj


if __name__ == "__main__":
    main()
