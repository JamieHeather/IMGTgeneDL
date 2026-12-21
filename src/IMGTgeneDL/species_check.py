#!/usr/bin/python3
# -*- coding: utf-8 -*-

"""
species_check.py
Assess species and TR locus coverage across IMGTgeneDL '-a' and '-m archive' FASTA outputs.
"""

import argparse
import collections as coll
import datetime
import os


LOCUS_CODES = ['A', 'B', 'G', 'D', 'H', 'K', 'L']
LOCUS_HEADERS = ['TRA', 'TRB', 'TRG', 'TRD', 'IGH', 'IGK', 'IGL']


def parse_args(argv=None):
    """
    Parse command-line arguments for species_check.py.

    :param argv: list or None, optional argument list for programmatic invocation.
    :return: argparse.Namespace, parsed CLI arguments.
    """
    parser = argparse.ArgumentParser(
        description="Summarise species and TR locus availability for stitchr from IMGTgeneDL FASTA files."
    )
    parser.add_argument(
        '-a', '--all_fasta', required=True, type=str,
        help="Path to FASTA file produced by IMGTgeneDL with '-a' (containing V-REGION and J-REGION sequences)."
    )
    parser.add_argument(
        '-m', '--archive_fasta', required=True, type=str,
        help="Path to FASTA file produced by IMGTgeneDL with '-m archive' (containing L-PART1, L-PART2, and constant sequences)."
    )
    parser.add_argument(
        '-s', '--species_tsv', required=False, type=str,
        help="Optional path to existing species.tsv lookup table for pre-filling common names."
    )
    parser.add_argument(
        '-o', '--out_file', required=False, type=str,
        help="Optional output TSV path. Defaults to '<YYYY-MM-DD>-species.tsv'."
    )
    return parser.parse_args(argv)


def normalise_species_plus(raw_species):
    """
    Strip subspecies/strain suffix after '_' and join spaces with '+'.

    :param raw_species: str, IMGT species string (e.g. 'Bos taurus_Hereford' or 'Bos+taurus').
    :return: str, normalised '+'-delimited genus/species string.
    """
    base_species = raw_species.strip().split('_', 1)[0].strip()
    return '+'.join(part for part in base_species.replace('+', ' ').split() if part)


def load_common_name_lookup(species_tsv_path):
    """
    Build a case-insensitive lookup mapping '+'-delimited species names to common names.

    :param species_tsv_path: str or None, path to existing species.tsv file.
    :return: dict, mapping uppercase '+'-delimited species name to common name.
    """
    lookup = {}
    if not species_tsv_path or not os.path.isfile(species_tsv_path):
        return lookup

    with open(species_tsv_path, 'r', encoding='utf-8') as handle:
        for idx, line in enumerate(handle):
            if idx == 0 or not line.strip():
                continue
            parts = line.rstrip('\r\n').split('\t')
            if len(parts) >= 2:
                common_name = parts[0].strip()
                species_key = normalise_species_plus(parts[1]).upper()
                if species_key and species_key not in lookup:
                    lookup[species_key] = common_name
    return lookup


def read_fasta_headers(fasta_path):
    """
    Read pipe-delimited FASTA header fields from an input FASTA file.

    :param fasta_path: str, path to input FASTA file.
    :return: list, list of header field lists split on '|'.
    """
    headers = []
    with open(fasta_path, 'r', encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('>'):
                headers.append(line[1:].strip().split('|'))
    return headers


def target_loci(gene_symbol):
    """
    Determine TR/IG locus codes associated with an IMGT gene symbol.

    :param gene_symbol: str, IMGT gene symbol from FASTA header field 1.
    :return: list, matching single-letter locus codes.
    """
    if len(gene_symbol) < 4 or not gene_symbol.startswith(('TR', 'IG')):
        return []

    locus = gene_symbol[2]
    segment = gene_symbol[3]
    matched = []

    if gene_symbol.startswith('TR'):
        if locus == 'A':
            matched.append('A')
            if '/DV' in gene_symbol:
                matched.append('D')
        elif locus in ('B', 'G'):
            matched.append(locus)
        elif locus == 'D':
            matched.append('D')
            if segment == 'V':
                matched.append('A')
    elif locus in ('H', 'K', 'L'):
        matched.append(locus)

    return matched


def record_feature(locus_features, region_label, source_kind):
    """
    Record detected region features ('V', 'J', 'L1', 'L2', 'C') for a locus.

    :param locus_features: set, feature tags recorded for a single species and locus.
    :param region_label: str, IMGT region label from FASTA header field 4.
    :param source_kind: str, source type ('all' for '-a' or 'archive' for '-m archive').
    """
    label = region_label.strip()
    if source_kind == 'all':
        if label == 'V-REGION':
            locus_features.add('V')
        elif label == 'J-REGION':
            locus_features.add('J')
    elif source_kind == 'archive':
        if label == 'L-PART1+L-PART2':
            locus_features.update({'L1', 'L2'})
        elif label.startswith('L-PART1'):
            locus_features.add('L1')
        elif label.startswith('L-PART2'):
            locus_features.add('L2')
        elif label.startswith(('EX', 'CH', 'CL')):
            locus_features.add('C')


def collect_species_features(all_fasta, archive_fasta):
    """
    Collect per-species, per-locus feature sets across '-a' and '-m archive' FASTAs.

    :param all_fasta: str, path to FASTA produced with '-a'.
    :param archive_fasta: str, path to FASTA produced with '-m archive'.
    :return: dict, mapping '+'-delimited species name -> locus code -> set of feature tags.
    """
    features = coll.defaultdict(lambda: {loc: set() for loc in LOCUS_CODES})

    sources = [
        (read_fasta_headers(all_fasta), 'all'),
        (read_fasta_headers(archive_fasta), 'archive'),
    ]

    for headers, source_kind in sources:
        for fields in headers:
            if len(fields) < 5:
                continue
            gene_symbol = fields[1].strip()
            species_norm = normalise_species_plus(fields[2])
            region_label = fields[4].strip()

            if not species_norm:
                continue

            for loc in target_loci(gene_symbol):
                record_feature(features[species_norm][loc], region_label, source_kind)

    return features


def classify_tier(locus_features):
    """
    Assign '✔', '~', or 'X' for stitchr readiness on a single locus.

    :param locus_features: set, feature tags detected for the locus.
    :return: str, '✔' if stitchr-eligible, '~' if partial data exists, else 'X'.
    """
    has_leader = {'L1', 'L2'}.issubset(locus_features)
    if has_leader and {'V', 'J', 'C'}.issubset(locus_features):
        return '✔'
    if len(locus_features) > 0:
        return '~'
    return 'X'


def build_tsv(features, common_name_lookup):
    """
    Build tab-separated species and locus summary table with common names.

    :param features: dict, mapping '+'-delimited species name -> locus code -> set of feature tags.
    :param common_name_lookup: dict, mapping uppercase '+'-delimited species name to common name.
    :return: str, formatted TSV output.
    """
    lines = ["\t".join(["Common Name", "Genus species"] + LOCUS_HEADERS)]
    for species_norm in sorted(features.keys(), key=lambda s: s.lower()):
        common_name = common_name_lookup.get(species_norm.upper(), "~!TBD!~")
        marks = [classify_tier(features[species_norm][loc]) for loc in LOCUS_CODES]
        lines.append("\t".join([common_name, species_norm] + marks))
    return "\n".join(lines) + "\n"


def run_species_check(all_fasta, archive_fasta, species_tsv=None, out_file=None):
    """
    Run species coverage assessment and write the output TSV file.

    :param all_fasta: str, path to FASTA produced with '-a'.
    :param archive_fasta: str, path to FASTA produced with '-m archive'.
    :param species_tsv: str or None, optional path to existing species.tsv file.
    :param out_file: str or None, optional output TSV path.
    :return: str, path to written TSV file.
    """
    features = collect_species_features(all_fasta, archive_fasta)
    lookup = load_common_name_lookup(species_tsv)
    tsv_output = build_tsv(features, lookup)

    out_path = out_file or (datetime.date.today().isoformat() + "-species.tsv")
    with open(out_path, 'w', encoding='utf-8') as handle:
        handle.write(tsv_output)
    return out_path


def main(argv=None):
    """
    Execute CLI entry point for species_check.py.

    :param argv: list or None, optional argument list for programmatic invocation.
    """
    parsed = parse_args(argv)
    run_species_check(
        all_fasta=parsed.all_fasta,
        archive_fasta=parsed.archive_fasta,
        species_tsv=parsed.species_tsv,
        out_file=parsed.out_file,
    )


if __name__ == '__main__':
    main()
