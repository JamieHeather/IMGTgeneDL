import copy
import datetime
import importlib
import importlib.resources as importlib_resources
import io
import pathlib
import sys
import warnings
from unittest.mock import MagicMock, patch

import pytest
import requests

SRC_DIR = str(pathlib.Path(__file__).resolve().parent.parent / "src")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

igd = importlib.import_module("IMGTgeneDL.IMGTgeneDL")
species_check = importlib.import_module("IMGTgeneDL.species_check")


@pytest.fixture
def sample_species_tsv(tmp_path):
    """Create a temporary species lookup TSV for testing."""
    path = tmp_path / "species.tsv"
    path.write_text(
        "Common Name\tGenus species\n"
        "HUMAN\tHomo+sapiens\n"
        "MOUSE\tMus+musculus\n"
        "DOG\tCanis+lupus+familiaris\n",
        encoding="utf-8",
    )
    return str(path)


@pytest.fixture
def sample_variants_tsv(tmp_path):
    """Create a temporary constant-region variant TSV for testing."""
    path = tmp_path / "c-region-variant-configs.tsv"
    path.write_text(
        "Species\tGene\tField(s)\n"
        "Homo+sapiens\tTRGC\tEX1+EX2A+EX2B+EX3\n"
        "Mus+musculus\tTRBC\tEX1+EX2+EX3+EX4+UTR\n",
        encoding="utf-8",
    )
    return str(path)


def _mock_response(text="", status_code=200, raise_http=False, raise_timeout=False):
    """Build a mock requests.Response object."""
    resp = MagicMock()
    resp.status_code = status_code
    resp.content = text.encode("utf-8")
    if raise_timeout:
        resp.raise_for_status.side_effect = requests.exceptions.Timeout("Request timed out")
    elif raise_http:
        http_err = requests.exceptions.HTTPError(
            f"{status_code} Server Error", response=MagicMock(status_code=status_code)
        )
        resp.raise_for_status.side_effect = http_err
    else:
        resp.raise_for_status.return_value = None
    return resp


# ---------------------------------------------------------------------------
# In-Package Data File & Formatting Tests
# ---------------------------------------------------------------------------

def test_packaged_tsv_files_exist_and_parse():
    """Verify bundled species and variant TSVs exist inside IMGTgeneDL and have valid headers."""
    pkg_files = importlib_resources.files("IMGTgeneDL")
    species_file = pkg_files / "species.tsv"
    variants_file = pkg_files / "c-region-variant-configs.tsv"

    assert species_file.is_file()
    assert variants_file.is_file()

    species_lines = species_file.read_text(encoding="utf-8").splitlines()
    assert len(species_lines) >= 2
    assert species_lines[0].split("\t")[:2] == ["Common Name", "Genus species"]

    variant_lines = variants_file.read_text(encoding="utf-8").splitlines()
    assert len(variant_lines) >= 1
    assert variant_lines[0].split("\t")[:3] == ["Species", "Gene", "Field(s)"]


def test_format_tsv_table_aligned_and_empty(tmp_path):
    """Test table formatting for normal TSVs and empty TSVs."""
    tsv_path = tmp_path / "sample.tsv"
    tsv_path.write_text("ColA\tColB\nshort\tlonger_value\n", encoding="utf-8")
    formatted = igd.format_tsv_table(str(tsv_path))
    lines = formatted.splitlines()
    assert len(lines) == 3
    assert "ColA" in lines[0] and "ColB" in lines[0]
    assert "---" in lines[1]
    assert "short" in lines[2] and "longer_value" in lines[2]

    empty_path = tmp_path / "empty.tsv"
    empty_path.write_text("", encoding="utf-8")
    assert igd.format_tsv_table(str(empty_path)) is None


# ---------------------------------------------------------------------------
# CLI Argument Parsing & Normalisation Tests (IMGTgeneDL)
# ---------------------------------------------------------------------------

def test_args_defaults_and_custom_flags(monkeypatch):
    """Test default and explicit CLI argument parsing."""
    monkeypatch.setattr("sys.argv", ["IMGTgeneDL.py"])
    parsed = vars(igd.args())
    assert parsed["in_species"] == "Homo+sapiens"
    assert parsed["loci"] == "AB"
    assert parsed["output_mode"] == "simple"
    assert parsed["common_names"] is False

    monkeypatch.setattr(
        "sys.argv",
        [
            "IMGTgeneDL.py",
            "-s", "Homo+sapiens,Mus+musculus",
            "-L", "ABGD",
            "-m", "archive",
            "-o", "custom_out",
            "--all_fasta", "a.fa",
            "--archive_fasta", "m.fa",
            "-pc",
            "-ps",
        ],
    )
    parsed2 = vars(igd.args())
    assert parsed2["in_species"] == "Homo+sapiens,Mus+musculus"
    assert parsed2["loci"] == "ABGD"
    assert parsed2["output_mode"] == "archive"
    assert parsed2["out_path"] == "custom_out"
    assert parsed2["all_fasta"] == "a.fa"
    assert parsed2["archive_fasta"] == "m.fa"
    assert parsed2["print_c_variants"] is True
    assert parsed2["print_species"] is True


def test_process_input_args_single_multi_and_wildcard(sample_species_tsv):
    """Test single species, comma-delimited multiple species, and '*' wildcard."""
    single = igd.process_input_args(
        {"in_species": "Homo+sapiens", "common_names": False, "output_mode": "simple"},
        sample_species_tsv,
    )
    assert single["species_list"] == ["Homo+sapiens"]
    assert single["common_names_list"] == ["HUMAN"]
    assert single["species"] == "Homo+sapiens"
    assert single["common_name"] == "HUMAN"

    multi_common = igd.process_input_args(
        {"in_species": "human, mouse", "common_names": True, "output_mode": "simple"},
        sample_species_tsv,
    )
    assert multi_common["species_list"] == ["Homo+sapiens", "Mus+musculus"]
    assert multi_common["common_names_list"] == ["HUMAN", "MOUSE"]

    wildcard = igd.process_input_args(
        {"in_species": "Homo+sapiens", "common_names": False, "output_mode": "archive"},
        sample_species_tsv,
    )
    assert wildcard["in_species"] == "*"
    assert wildcard["loci"] == "ALL"
    assert wildcard["out_path"] == "IMGTgeneDL-SupplementarySequences-nt"
    assert len(wildcard["species_list"]) == 3


def test_process_input_args_stitchr_mode_and_errors(sample_species_tsv):
    """Test stitchr mode overrides and invalid species error handling."""
    stitchr_cfg = igd.process_input_args(
        {"in_species": "HUMAN", "common_names": True, "output_mode": "stitchr"},
        sample_species_tsv,
    )
    assert stitchr_cfg["get_all_regions"] is True
    assert stitchr_cfg["loci"] == "TR"

    with pytest.raises(IOError):
        igd.process_input_args(
            {"in_species": "   ", "common_names": False, "output_mode": "simple"},
            sample_species_tsv,
        )

    with pytest.raises(IOError):
        igd.process_input_args(
            {"in_species": "Homo_sapiens", "common_names": False, "output_mode": "simple"},
            sample_species_tsv,
        )

    with pytest.raises(IOError):
        igd.process_input_args(
            {"in_species": "UNKNOWN+SPECIES", "common_names": False, "output_mode": "simple"},
            sample_species_tsv,
        )

    with pytest.raises(IOError):
        igd.process_input_args(
            {"in_species": "KLINGON", "common_names": True, "output_mode": "simple"},
            sample_species_tsv,
        )


# ---------------------------------------------------------------------------
# Loci, Genes, URLs, & Output Naming Tests
# ---------------------------------------------------------------------------

def test_determine_loci_valid_all_and_invalid():
    """Test locus filtering, 'TR' expansion, and warning on invalid characters."""
    assert igd.determine_loci({"loci": "TR"}) == ["A", "B", "G", "D"]
    assert igd.determine_loci({"loci": "ba"}) == ["A", "B"]

    with pytest.warns(UserWarning, match="invalid loci"):
        invalid_res = igd.determine_loci({"loci": "AZ"})
    assert invalid_res == ["A"]


def test_determine_genes_modes_and_custom_x():
    """Test gene selection across archive, all_regions, flags, -x, and missing flags."""
    g_types = copy.deepcopy(igd.default_gene_types)
    s_types = copy.deepcopy(igd.search_gene_dict)
    genes, g_types, s_types = igd.determine_genes(
        {"output_mode": "archive", "get_all_regions": False}, g_types, s_types
    )
    assert genes == ["C", "X1", "X2"]
    assert g_types["X1"] == ["L-PART1"]
    assert g_types["X2"] == ["L-PART2"]
    assert s_types["X1"] == "V" and s_types["X2"] == "V"

    g_types2 = copy.deepcopy(igd.default_gene_types)
    s_types2 = copy.deepcopy(igd.search_gene_dict)
    genes2, _, _ = igd.determine_genes(
        {"output_mode": "simple", "get_all_regions": True}, g_types2, s_types2
    )
    assert genes2 == ["L", "V", "D", "J", "C"]

    g_types3 = copy.deepcopy(igd.default_gene_types)
    s_types3 = copy.deepcopy(igd.search_gene_dict)
    genes3, g_types3, s_types3 = igd.determine_genes(
        {
            "output_mode": "simple",
            "get_all_regions": False,
            "get_l": True,
            "get_v": False,
            "get_d": False,
            "get_j": False,
            "get_c": False,
            "get_x": "L-PART1=V,J-RS=J",
        },
        g_types3,
        s_types3,
    )
    assert genes3 == ["L", "X1", "X2"]
    assert g_types3["X1"] == ["L-PART1"]
    assert s_types3["X2"] == "J"

    with pytest.raises(IOError):
        igd.determine_genes(
            {
                "output_mode": "simple",
                "get_all_regions": False,
                "get_l": False,
                "get_v": False,
                "get_d": False,
                "get_j": False,
                "get_c": False,
                "get_x": "INVALID_NO_EQUALS",
            },
            copy.deepcopy(igd.default_gene_types),
            copy.deepcopy(igd.search_gene_dict),
        )

    with pytest.raises(IOError):
        igd.determine_genes(
            {
                "output_mode": "simple",
                "get_all_regions": False,
                "get_l": False,
                "get_v": False,
                "get_d": False,
                "get_j": False,
                "get_c": False,
                "get_x": None,
            },
            copy.deepcopy(igd.default_gene_types),
            copy.deepcopy(igd.search_gene_dict),
        )


def test_get_url_variants_and_invalid_combo():
    """Test GENE-DB bulk URL selection and invalid gapped + allP combination."""
    url1, sfx1 = igd.get_url({"gapped": False, "in_frame_p": False}, "https://example.org/")
    assert url1.endswith("WithoutGaps-F+ORF+allP")
    assert sfx1 == ["IMGT-GENEDB", "ungapped", "allP"]

    url2, sfx2 = igd.get_url({"gapped": False, "in_frame_p": True}, "https://example.org/")
    assert url2.endswith("WithoutGaps-F+ORF+inframeP")
    assert sfx2 == ["IMGT-GENEDB", "ungapped", "inframeP"]

    url3, sfx3 = igd.get_url({"gapped": True, "in_frame_p": True}, "https://example.org/")
    assert url3.endswith("WithGaps-F+ORF+inframeP")
    assert sfx3 == ["IMGT-GENEDB", "gapped", "inframeP"]

    with pytest.raises(IOError):
        igd.get_url({"gapped": True, "in_frame_p": False}, "https://example.org/")


def test_name_out_file_and_today(tmp_path):
    """Test output filename generation, extension appending, path errors, and ISO date."""
    assert igd.today() == datetime.datetime.today().date().isoformat()

    custom_no_ext = tmp_path / "my_out"
    res = igd.name_out_file({"out_path": str(custom_no_ext)}, ["ignored"])
    assert res == str(custom_no_ext) + ".fasta"

    with pytest.raises(IOError):
        igd.name_out_file({"out_path": str(tmp_path) + "/"}, ["ignored"])

    with pytest.raises(IOError):
        igd.name_out_file({"out_path": str(tmp_path) + "/nonexistent_dir/out.fasta"}, ["ignored"])

    with patch.object(igd, "get_release", return_value="202601-1"):
        auto_name = igd.name_out_file({"out_path": None}, ["Homo+sapiens", "AB", "V"])
    assert auto_name == f"{igd.today()}_202601-1_Homo+sapiens_AB_V.fasta"


# ---------------------------------------------------------------------------
# Network / 503 Timeout / Scraping / Sequence Assembly Tests
# ---------------------------------------------------------------------------

def test_download_genedb_and_get_release_503_and_timeout(tmp_path):
    """Test 503 HTTPError and Timeout raise ConnectionError without leaving corrupt output."""
    out_file = tmp_path / "bulk.fasta"
    resp_503 = _mock_response(raise_http=True, status_code=503)
    with patch.object(igd, "get", return_value=resp_503) as mock_get:
        with pytest.raises(ConnectionError):
            igd.download_genedb("https://example.org/bulk", str(out_file), timeout=5)
        mock_get.assert_called_once_with("https://example.org/bulk", verify=False, timeout=5)
    assert not out_file.exists()

    resp_timeout = _mock_response(raise_timeout=True)
    with patch.object(igd, "get", return_value=resp_timeout):
        with pytest.raises(ConnectionError):
            igd.get_release("https://example.org/", timeout=2)

    resp_ok = _mock_response(text="202604-2")
    with patch.object(igd, "get", return_value=resp_ok):
        assert igd.get_release("https://example.org/") == "202604-2"


def test_page_scrape_success_empty_and_503():
    """Test HTML FASTA extraction, missing FASTA warning, and HTTP 503 failure."""
    html_ok = "<html><body><pre>\n>ACC1|TRAV1*01|Homo sapiens|F|V-REGION|\nATGCGT\n<br></body></html>"
    with patch.object(igd, "get", return_value=_mock_response(text=html_ok)):
        scraped = igd.page_scrape("https://example.org/scrape", timeout=10)
    assert scraped.startswith(">ACC1|TRAV1*01")
    assert "ATGCGT" in scraped

    with pytest.warns(UserWarning, match="No FASTA entries detected"):
        with patch.object(igd, "get", return_value=_mock_response(text="<html>no fasta</html>")):
            assert igd.page_scrape("https://example.org/empty") is None

    with patch.object(igd, "get", return_value=_mock_response(raise_http=True, status_code=503)):
        with pytest.raises(ConnectionError):
            igd.page_scrape("https://example.org/503")


def test_readfa_fastafy_dna_check_translate_and_concat_constants():
    """Test FASTA reader, wrapper, DNA validator, translation, and constant exon concatenation."""
    fa_stream = io.StringIO(">r1\nATGC\nGTAA\n>r2\nGGGG\n")
    records = list(igd.readfa(fa_stream))
    assert records == [("r1", "ATGCGTAA"), ("r2", "GGGG")]

    wrapped = igd.fastafy("hdr", "A" * 80)
    assert wrapped.splitlines() == [">hdr", "A" * 60, "A" * 20]

    assert igd.dna_check("acgtACGT") is True
    assert igd.dna_check("ACGTN") is False

    assert igd.translate("ATGAAATAG") == "MK*"
    assert igd.translate("ATGAAAT") == "MK"

    exon_reads = (
        ">A1|TRAC*01|Homo sapiens|F|EX1| | | | | | | | | |\nATGCGT\n"
        ">A2|TRAC*01|Homo sapiens|F|EX2| | | | | | | | | |\nTTATAT\n"
        ">A3|TRAC*01|Homo sapiens|F|EX3| | | | | | | | | |\nGAGGTG\n"
        ">A4|TRAC*01|Homo sapiens|F|EX4UTR| | | | | | | | | |\nAAACCCGGGTTT\n"
    )
    assembled = igd.concat_constants(exon_reads, "EX1+EX2+EX3+EX4UTR")
    header_line, seq_line = assembled.splitlines()
    header_parts = header_line[1:].split("|")
    assert set(header_parts[0].split(",")) == {"A1", "A2", "A3", "A4"}
    assert header_parts[1] == "TRAC*01"
    assert header_parts[2] == "Homo sapiens"
    assert header_parts[4] == "EX1+EX2+EX3+EX4UTR"
    assert seq_line == "ATGCGTTTATATGAGGTGAAACCCGGGTTT"

    clash_reads = exon_reads + ">A5|TRAC*01|Homo sapiens|F|EX1|\nCCCC\n"
    with pytest.raises(IOError, match="Exon clash"):
        igd.concat_constants(clash_reads, "EX1+EX2+EX3+EX4UTR")


def test_import_common_names_and_species_specific_constants(sample_species_tsv, sample_variants_tsv, tmp_path):
    """Test species lookup and constant exon variant loading."""
    names = igd.import_common_names(sample_species_tsv)
    assert names["HUMAN"] == "Homo+sapiens"

    with pytest.raises(IOError):
        igd.import_common_names(str(tmp_path / "missing.tsv"))

    updated = igd.get_species_specific_constants(
        "Homo+sapiens", copy.deepcopy(igd.constant_regions_exons), sample_variants_tsv
    )
    assert "EX1+EX2A+EX2B+EX3" in updated["TRGC"]

    with pytest.warns(UserWarning, match="Failed to read the constant region variant file"):
        fallback = igd.get_species_specific_constants(
            "Homo+sapiens", copy.deepcopy(igd.constant_regions_exons), str(tmp_path / "nope.tsv")
        )
    assert fallback["TRGC"] == ["EX1+EX2+EX3"]


def test_get_specific_items_and_output_stitchr_format(tmp_path, monkeypatch):
    """Test specific region scraping and stitchr directory/file output generation."""
    monkeypatch.chdir(tmp_path)

    def fake_scrape(url, timeout=30):
        if "TRBV" in url and "V-REGION" in url:
            return ">B1|TRBV1*01|Homo sapiens|F|V-REGION|\nATGCGT\n"
        if "TRBJ" in url and "J-REGION" in url:
            return ">B2|TRBJ1-1*01|Homo sapiens|F|J-REGION|\nTTTTGGGGTGGAGGTTCT\n"
        if "TRBC" in url and "EX1" in url:
            return ">B3|TRBC1*01|Homo sapiens|F|EX1|\nATGAAATTT\n"
        if "TRBC" in url and "EX2" in url:
            return ">B4|TRBC1*01|Homo sapiens|F|EX2|\nTAA\n"
        if "TRBC" in url and "EX2" in url:
            return ">B5|TRBC1*01|Homo sapiens|F|EX3|\nGGG\n"
        if "TRBC" in url and "EX2" in url:
            return ">B6|TRBC1*01|Homo sapiens|F|EX4|\nCCC\n"
        return None

    const_exons = {
        "TRAC": ["EX1+EX2+EX3+EX4UTR"],
        "TRBC": ["EX1+EX2+EX3+EX4"],
        "TRGC": ["EX1+EX2+EX3"],
        "TRDC": ["EX1+EX2+EX3+EX4UTR"]
    }
    with patch.object(igd, "page_scrape", side_effect=fake_scrape):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fasta_out = igd.get_specific_items(
                ["B"], ["V", "J"], const_exons, copy.deepcopy(igd.default_gene_types), "Homo+sapiens"
            )
    assert ">B1|TRBV1*01" in fasta_out

    rich_fasta = (
        ">H1|TRAV1*01|Homo sapiens|F|L-PART1+L-PART2|\nATGCGT\n"
        ">H2|TRAV1*01|Homo sapiens|F|V-REGION|\nATGCGT\n"
        ">H3|TRAJ1*01|Homo sapiens|F|J-REGION|\nTTTTGGGGTGGAGGTTCTACGTACGTACGTACGT\n"
        ">H4|TRAC|Homo sapiens|F|EX1+EX2+EX3+EX4UTR|\nATGAAATTTTAACCC\n"
    )
    with patch.object(igd, "get_release", return_value="202604-2"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out_dir = igd.output_stitchr_format({"common_name": "HUMAN"}, rich_fasta)

    assert out_dir == "HUMAN/"
    assert (tmp_path / "HUMAN" / "imgt-data.fasta").is_file()
    assert (tmp_path / "HUMAN" / "TRA.fasta").is_file()
    assert (tmp_path / "HUMAN" / "J-region-motifs.tsv").is_file()
    assert (tmp_path / "HUMAN" / "C-region-motifs.tsv").is_file()
    assert (tmp_path / "HUMAN" / "data-production-date.tsv").is_file()


# ---------------------------------------------------------------------------
# species_check.py Tests
# ---------------------------------------------------------------------------

def test_species_check_normalisation_loci_features_and_tiers(tmp_path, sample_species_tsv):
    """Test subspecies collapsing, shared TRDV/TRAV locus mapping, tiers, and output file."""
    assert species_check.normalise_species_plus("Bos taurus_Hereford") == "Bos+taurus"
    assert species_check.normalise_species_plus("Canis lupus familiaris_boxer") == "Canis+lupus+familiaris"

    assert set(species_check.target_loci("TRAV1*01/DV6")) == {"A", "D"}
    assert set(species_check.target_loci("TRDV1*01")) == {"A", "D"}
    assert species_check.target_loci("TRBV1*01") == ["B"]
    assert species_check.target_loci("TRGJ1*01") == ["G"]
    assert species_check.target_loci("TRDD1*01") == ["D"]
    assert species_check.target_loci("IGHV1*01") == ["H"]
    assert species_check.target_loci("FAKE*01") == []

    assert species_check.classify_tier({"L1", "L2", "V", "J", "C"}) == "✔"
    assert species_check.classify_tier({"V"}) == "~"
    assert species_check.classify_tier(set()) == "X"

    all_fa = tmp_path / "all.fasta"
    arch_fa = tmp_path / "archive.fasta"
    out_tsv = tmp_path / "summary.tsv"

    all_fa.write_text(
        ">1|TRAV1*01|Bos taurus_Hereford|F|V-REGION||100 nt|\nATGC\n"
        ">2|TRAJ1*01|Bos taurus_Holstein|F|J-REGION||60 nt|\nATGC\n"
        ">3|TRBV1*01|Novel species_strainA|F|V-REGION||100 nt|\nATGC\n",
        encoding="utf-8",
    )
    arch_fa.write_text(
        ">4|TRAV1*01|Bos taurus|F|L-PART1||40 nt|\nATGC\n"
        ">5|TRAV1*01|Bos taurus_Brown Swiss|F|L-PART2||30 nt|\nATGC\n"
        ">6|TRAC|Bos taurus|F|EX1+EX2+EX3+EX4UTR||300 nt|\nATGC\n",
        encoding="utf-8",
    )

    written = species_check.run_species_check(
        all_fasta=str(all_fa),
        archive_fasta=str(arch_fa),
        species_tsv=sample_species_tsv,
        out_file=str(out_tsv),
    )
    assert written == str(out_tsv)

    rows = out_tsv.read_text(encoding="utf-8").splitlines()
    assert rows[0] == "Common Name\tGenus species\tTRA\tTRB\tTRG\tTRD\tIGH\tIGK\tIGL"
    by_species = {r.split("\t")[1]: r.split("\t") for r in rows[1:]}
    assert by_species["Bos+taurus"] == ["~!TBD!~", "Bos+taurus", "✔", "X", "X", "X", "X", "X", "X"]
    assert by_species["Novel+species"] == ["~!TBD!~", "Novel+species", "X", "~", "X", "X", "X", "X", "X"]


def test_species_check_cli_entry_point(tmp_path):
    """Test species_check.main() with CLI arguments."""
    all_fa = tmp_path / "a.fa"
    arch_fa = tmp_path / "m.fa"
    out_fa = tmp_path / "cli_out.tsv"
    all_fa.write_text(">1|TRBV1*01|Homo sapiens|F|V-REGION||90 nt|\nATGC\n", encoding="utf-8")
    arch_fa.write_text("", encoding="utf-8")

    species_check.main(["-a", str(all_fa), "-m", str(arch_fa), "-o", str(out_fa)])
    assert out_fa.is_file()
    assert "Homo+sapiens\tX\t~\tX\tX" in out_fa.read_text(encoding="utf-8")

def test_args_and_process_input_args_v080_filters(monkeypatch, tmp_path):
    """Test -f/--functionality, -f5/--filter_5p_partial, -f3/--filter_3p_partial, and IG loci."""
    sp_file = tmp_path / "species.tsv"
    sp_file.write_text("Common Name\tGenus species\nHUMAN\tHomo+sapiens\n", encoding="utf-8")

    monkeypatch.setattr(
        "sys.argv",
        ["IMGTgeneDL.py", "-L", "IG", "-f", "f,orf", "-f5", "-f3"],
    )
    parsed = vars(igd.args())
    assert parsed["loci"] == "IG"
    assert parsed["functionality"] == "f,orf"
    assert parsed["filter_5p_partial"] is True
    assert parsed["filter_3p_partial"] is True

    processed = igd.process_input_args(parsed, str(sp_file))
    assert processed["functionality_filter"] == {"F", "ORF"}

    all_cfg = igd.process_input_args(
        {"in_species": "HUMAN", "common_names": True, "output_mode": "simple", "functionality": "ALL"},
        str(sp_file),
    )
    assert all_cfg["functionality_filter"] is None

    with pytest.raises(IOError):
        igd.process_input_args(
            {"in_species": "HUMAN", "common_names": True, "output_mode": "simple", "functionality": "F,BOGUS"},
            str(sp_file),
        )


def test_determine_loci_tr_ig_and_all():
    """Test TR, IG, and ALL locus expansions."""
    assert igd.determine_loci({"loci": "TR"}) == ["A", "B", "G", "D"]
    assert igd.determine_loci({"loci": "IG"}) == ["H", "K", "L"]
    assert igd.determine_loci({"loci": "ALL"}) == list(igd.loci_ids.keys())


def test_filter_fasta_records_functionality_and_partiality():
    """Test functionality stripping/filtering, 5'/3' partial filtering, and warning logs."""
    fasta = (
        ">A1|IGHV1-2*01|Homo sapiens|(F)|V-REGION|||||||||partial in 5'|\nATGC\n"
        ">A2|IGHV1-3*01|Homo sapiens|[ORF]|V-REGION|||||||||partial in 3'|\nATGC\n"
        ">A3|IGHV1-4*01|Homo sapiens|P|V-REGION|||||||||partial in 5' and in 3'|\nATGC\n"
        ">A4|IGHV1-5*01|Homo sapiens|F|V-REGION||||||||||\nATGC\n"
    )

    with pytest.warns(UserWarning) as rec_func:
        filtered_func = igd.filter_fasta_records(fasta, allowed_func={"F", "ORF"})
    assert ">A4|IGHV1-5*01" in filtered_func
    assert ">A1|IGHV1-2*01" in filtered_func
    assert ">A2|IGHV1-3*01" in filtered_func
    assert ">A3|IGHV1-4*01" not in filtered_func
    assert any("IGHV1-4*01" in str(w.message) and "functionality" in str(w.message) for w in rec_func)

    with pytest.warns(UserWarning) as rec_5p:
        filtered_5p = igd.filter_fasta_records(fasta, filter_5p=True)
    assert ">A1|IGHV1-2*01" not in filtered_5p
    assert ">A3|IGHV1-4*01" not in filtered_5p
    assert ">A2|IGHV1-3*01" in filtered_5p
    assert ">A4|IGHV1-5*01" in filtered_5p
    assert any("IGHV1-2*01" in str(w.message) and "5'" in str(w.message) for w in rec_5p)

    with pytest.warns(UserWarning) as rec_3p:
        filtered_3p = igd.filter_fasta_records(fasta, filter_3p=True)
    assert ">A2|IGHV1-3*01" not in filtered_3p
    assert ">A3|IGHV1-4*01" not in filtered_3p
    assert ">A1|IGHV1-2*01" in filtered_3p
    assert ">A4|IGHV1-5*01" in filtered_3p
    assert any("IGHV1-3*01" in str(w.message) and "3'" in str(w.message) for w in rec_3p)


def test_igh_constant_targets_and_membranous_concat():
    """Test IGH constant target expansion and _M suffix assembly without hardcoded EX1."""
    const_map = {
        "TRAC": ["EX1+EX2+EX3+EX4UTR"],
        "IGHM": ["CH1+CH2"],
        "IGHM_M": ["CH1+CH2+M1"],
        "IGKC": ["CL"],
    }
    targets = igd.get_c_gene_targets("H", const_map)
    assert ("IGHM", "IGHM", ["CH1+CH2"]) in targets
    assert ("IGHM", "IGHM_M", ["CH1+CH2+M1"]) in targets

    exon_reads = (
        ">M1|IGHM|Homo sapiens|F|CH1|\nATGCGT\n"
        ">M2|IGHM|Homo sapiens|F|CH2|\nTAA\n"
    )
    assembled = igd.concat_constants(exon_reads, "CH1+CH2", is_membranous=True)
    header, seq = assembled.splitlines()
    parts = header[1:].split("|")
    assert parts[1] == "IGHM_M"
    assert parts[2] == "Homo sapiens"
    assert seq == "ATGCGTTAA"

    with patch.object(igd, "page_scrape", return_value=">M1|IGHM|Homo sapiens|F|CH1|\nATGCGT\n"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = igd.get_specific_items(["H"], ["C"], {"IGHM": ["CH1"]}, copy.deepcopy(igd.default_gene_types), "Homo+sapiens")
    assert ">M1|IGHM|" in out


def test_species_check_ig_loci_and_features(tmp_path):
    """Test species_check target_loci and CH/CL archive feature detection."""
    assert species_check.target_loci("IGHV1-2*01") == ["H"]
    assert species_check.target_loci("IGKV1-5*01") == ["K"]
    assert species_check.target_loci("IGLV1-40*01") == ["L"]

    all_fa = tmp_path / "all_ig.fa"
    arch_fa = tmp_path / "arch_ig.fa"
    out_tsv = tmp_path / "ig_species.tsv"

    all_fa.write_text(
        ">1|IGHV1-2*01|Homo sapiens|F|V-REGION||100 nt|\nATGC\n"
        ">2|IGHJ1*01|Homo sapiens|F|J-REGION||50 nt|\nATGC\n",
        encoding="utf-8",
    )
    arch_fa.write_text(
        ">3|IGHV1-2*01|Homo sapiens|F|L-PART1||40 nt|\nATGC\n"
        ">4|IGHV1-2*01|Homo sapiens|F|L-PART2||30 nt|\nATGC\n"
        ">5|IGHM|Homo sapiens|F|CH1+CH2+CH3+CH4||300 nt|\nATGC\n",
        encoding="utf-8",
    )

    species_check.run_species_check(str(all_fa), str(arch_fa), out_file=str(out_tsv))
    rows = out_tsv.read_text(encoding="utf-8").splitlines()
    assert rows[0] == "Common Name\tGenus species\tTRA\tTRB\tTRG\tTRD\tIGH\tIGK\tIGL"
    assert rows[1] == "~!TBD!~\tHomo+sapiens\tX\tX\tX\tX\t✔\tX\tX"
