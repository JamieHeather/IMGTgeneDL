# `IMGTgeneDL`

## 0.8.0
##### Jamie Heather | Last updated: 2026-12

This tool provides an alternative way to access TCR and IG genes stored in [IMGT/GENE-DB](http://www.imgt.org/genedb/) via the command-line, aiming to:

* Make it easier to incorporate IMGT sequences into analysis pipelines
* Keep those sequences updated
* Maintain information as to the provenance of the data

It was mostly built to download human and mouse TCR sequences, so that's what is most tested, but it's readily adaptable to other species and loci.

## Usage

This version has primarily been tested on Python 3.14. It requires Python >3.9.

### Installation

```bash
pip install IMGTgeneDL
```

### Download specific gene types

The primary way this package is intended to be used is to tell it the species, loci, and sequence types that you want. This will be downloaded and saved to a file named with the dat, the [IMGT release](http://www.imgt.org/download/GENE-DB/RELEASE) used, and details of the combination of parameters searched for (unless overriden with the `-o / --out_path` flag).

#### Species

The tool is typically run on single species at a time, given via the `-s / --species` flag as a full genus species with a '+' symbol in place of the space. E.g.:

* `-s Homo+sapiens`
* `-s Mus+musculus`

Note that it doesn't seem that the IMGT URL interface will accept either genus or species alone, and it can be particular about formatting so maintaining proper case is advised. However it seems to download sub-species (e.g.\ searching for Mus+musculus will return all covered strains).

Alternatively, users can use the `-n / --common_names` flag, and provide a common name. This only works for species that are included in the provided `species.tsv` file, which maps a common name into a scientific one for all the species for which sufficient data exists in IMGT at the time of writing. This can be specified like so:

* `... -n -s human ...`
* `... -n -s SHEEP ...`

Users can also supply multiple species via a comma-delimited list, either as Latin or common names, e.g.:

* `... -s Homo+sapiens,Mus+musculus ...`
* `... -n -s HUMAN,MOUSE`

Alternatively a given selection can be harvest for all species (featured in the `species.tsv` file, that resides inside the installed `IMGTgeneDL` directory) using an asterisk in quote marks, i.e.:

* `... -s "*" ...`

#### Loci

This package is currently configured to download the seven commonly studied adaptive receptor loci:

* A / TRA / alpha
* B / TRB / beta
* G / TRG / gamma
* D / TRD / delta
* H / IGH / heavy
* K / IGK / kappa
* L / IGL / lambda

These must be provided to `IMGTgeneDL` using the `-L / --loci` flag, giving it the desired loci as a string of characters, e.g. `-L AB` to just download alpha and beta sequences, or `-L G` to just download gamma. Alternatively `-L TR` will simply download all four TCR chains' sequences (equivalent to `-L ABGD`), `-L IG` will download all three IG loci, or `-L all` will get everything.

#### Sequence types

This tool was initially designed to help in the aid in the analysis of typical expressed TCR repertoires, and thus is configured by default to download the relevant parts of the loci that end up involved in expressed transcripts. The download of each is achieved using specific flags:

* `-l / --get_l`: download leader sequences
* `-v / --get_v`: download V sequences
* `-d / --get_d`: download D sequences
* `-j / --get_j`: download J sequences
* `-c / --get_c`: download constant region sequences

Note that these can be combined, e.g. `-vdj` will just download the V, D, and J gene sequences. Alternatively users can apply the `-r / --get_all_regions` flag to just download all of these regions (equivalent to `-lvdjc`).

#### Additional filtering

TODO

##### Examples

The following is the basic command to download all relevant human sequences for all chains:
```bash
IMGTgeneDL -s Homo+sapiens -L TR -r
```

While this is a command to just download delta chain J genes from mice:
```bash
IMGTgeneDL -n -s mouse -j -L D
```

#### Downloading any IMGT sequence type

IMGT genes are annotated with a large number of other sequence features that advanced users may wish to download, in addition to the basic coding features the flags described above. To download these users can make use of the `-x / --get_x` command line input, with multiple regions able to be requested, separated by commas, with any apostrophes escaped with a backslash. As all fields need to relate to a V/D/J/C gene, these must also be specified, after an '=' symbol. For example:

```bash
# Download human TRBJ recombination signals
IMGTgeneDL -L B -x J-RS=J

# Download human TRA V gene leaders and J gene RSS sequences
IMGTgeneDL -L A -x L-PART1+L-PART2=V,J-RS=J

# Download TRD 5' UTRs for all species
IMGTgeneDL -L D -x 5\'UTR=V -s "*"
```

Note that output files produced in this manner will not be labelled with every user-specified gene type - instead output files will be labelled 'X1', or 'X1X2...' and so on, depending on how many fields were requested. 

In order to allow for IMGT introducing or changing field names none are hard-coded into `IMGTgeneDL`. Field names can be identified by looking at the IMGT documentation, or by running [a query via the IMGT/GENE-DB web interface](https://www.imgt.org/genedb/). Please ensure you're getting the field name correct, as `IMGTgeneDL` won't give an error message if an incorrect name is returned (as it cannot distinguish that from a species/locus combination that just lacks data on IMGT). 

### Download whole database

If no locus and gene type flags are used, or if the `-a / --get_all` flag is used, then `IMGTgeneDL` will just download [the whole of GENE-DB](http://www.imgt.org/download/GENE-DB/) - all species, all **default** genes, all loci. By default this downloads the [ungapped nucleotide file, with all pseudogenes](http://www.imgt.org/download/GENE-DB/IMGTGENEDB-ReferenceSequences.fasta-nt-WithoutGaps-F+ORF+allP), and saves this to a file named with the date and the [IMGT release](http://www.imgt.org/download/GENE-DB/RELEASE) used. This can be changed using the following flags:

* `-gap / --gapped`: downloads the gapped FASTA instead of the ungapped
* `-ifp / --in_frame_p`: downloads the 'inframeP' FASTA instead of the 'allP'
* `-o / --out_path`: as above, sets the path to a specific file if you don't wish to use the automatic names or save in the same directory

Note that IMGT only includes V, D, and J genes, along with C region components in the flat file. Additional features (including leaders) need to be downloaded separately, e.g. via the `--get_x` flag. 

### Output modes

This script has the option to specify different types of mode, selected via the `-m / --output_mode` flag. Currently the options are: 

#### `simple` mode

Simple mode outputs a single date-/version-stamped FASTA file of the requested loci/regions for a given species, as specified by the command line flag options described above.

#### `stitchr` mode

Stitchr mode downloads and formats sequence data suitable for use with [Stitchr, the tool for generation of complete coding nucleotide sequences from minimal V/J/CDR3 information](https://github.com/JamieHeather/stitchr). 

This mode downloads all loci for all regions that are available for the requested species, and saves them in a folder named after the common name of that species. That directory will contain the following files:

* `data-production-date.tsv`
    * Contains information about the IMGT and script versions used to generate this data
    * Note that as of version 0.6.1 the names of these fields has changed slightly, to allow for a more standardised metadata handling in downstream scripts
* `imgt-data.fasta`
    * Contains all of the FASTA reads that were successfully downloaded for this species
* `J-region-motifs.tsv`
    * Contains automatically inferred CDR3 junction ending motifs and residues (using the process established in [the autoDCR TCR assignation tool](https://github.com/JamieHeather/autoDCR)), for use in finding the ends of junctions in `stitchr`
* `C-region-motifs.tsv`
    * Contains automatically inferred in-frame constant region peptide sequences, for use in finding the correct frame of stitched sequences
* `TR[A/B/G/D].fasta`
    * FASTA files of the individual loci's genes

It is simply run by specifying the mode and the desired species, either using common or scientific names:

```
IMGTgeneDL -s human -n -m stitchr
IMGTgeneDL -s Homo+sapiens -m stitchr
```

The script will only output a FASTA file for a specific locus if there is sufficient information for `stitchr` to use, i.e. there must be at least one leader, variable, joining, and constant region sequence, which are not currently available for all sequences that are listed in the database. In order to be used by `stitchr` it also appends an additional field to the end of the IMGT-provided FASTA header after a '~' character, labeling it's sequence type (LEADER/VARIABLE/JOINING/CONSTANT), allowing for explicit type declaration in the face of potentially variable IMGT-provided fields.

However note that while this script will generate files if those conditions are met, these data may not be sufficient for functional `stitchr` operation without manually adding sequences (e.g. if no matching leader/variable regions are found). It's recommended that users take care when using these tools for species with relatively little banked data. 

Also note that `stitchr` mode will filter out any FASTA reads containing ambiguous or non-DNA residues, which are present for some species. All TRDV genes are also included in the `TRA.fasta` files by default, as [(at least in humans) all can be found rearranged with TRAJ genes](https://doi.org/10.1016/j.immuno.2025.100058).

#### `archive` mode

Archive mode provides a way to bank some additional sequence features that are required for full-length receptor expression, but which are not shared in the static IMGT/GENE-DB FASTAs released via [the IMGT download page](https://imgt.org/download/GENE-DB/) (obtainable via `IMGTgeneDL -a`). Specifically it downloads the individual leader regions (L-PART1 and L-PART2), and combined constant regions - which are used by tools like [`stitchr`](https://github.com/JamieHeather/stitchr/) and [`autodcr`](https://github.com/JamieHeather/autoDCR/) for more complete cDNA sequence production or annotation - with a view to improving archiving efforts (e.g. [`genedb-releases`](https://github.com/JamieHeather/genedb-releases/)).

It is run like so, without any additional parameters:

```
IMGTgeneDL -m archive
```

As there is no option to bulk download such regions from IMGT for >1 species, this then triggers the script to perform GENElect API calls for *all species* that are currently available (see section below) in turn. Note that this will typically take several minutes. 
 
The sequences produced will be saved in a FASTA in the current working directory titled `IMGTgeneDL-SupplementarySequences-nt`. 

#### `species` mode

This package makes use of a table located in `species.tsv` at its install location, which contains a list of species featured in IMGT/GENE-DB. It also contains a column of their common names (for use with the `-n` flag), as well as a quick measure of which loci for which there are data available.

The contents of this file can be printed by using the `-ps / --print_species` flag (`IMGTgeneDL -ps`). The table currently looks like this:

| Common Name | Genus species | TRA | TRB | TRG | TRD | IGH | IGK | IGL |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| COW | Bos+taurus | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| DROMEDARY | Camelus+dromedarius | ~ | ✔ | ✔ | ~ | X | ~ | X |
| DOG | Canis+lupus+familiaris | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| GOAT | Capra+hircus | X | X | X | X | X | ~ | ~ |
| SOOTY_MANGABEY | Cercocebus+atys | X | X | X | X | X | X | X |
| GRASS_CARP | Ctenopharyngodon+idella | X | X | X | X | ~ | X | X |
| ZEBRAFISH | Danio+rerio | ~ | X | X | ~ | ✔ | X | X |
| HORSE | Equus+caballus | X | X | X | X | ~ | ~ | X |
| CAT | Felis+catus | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| CHICKEN | Gallus+gallus | X | X | X | X | ~ | X | ~ |
| GORILLA | Gorilla+gorilla+gorilla | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| NAKED_MOLE-RAT | Heterocephalus+glaber | ✔ | ✔ | ✔ | ✔ | X | X | X |
| HUMAN | Homo+sapiens | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| RING-TAILED_LEMUR | Lemur+catta | X | X | X | X | ~ | ~ | ~ |
| CYNOMOLGUS_MONKEY | Macaca+fascicularis | X | ✔ | X | X | ✔ | X | X |
| RHESUS_MONKEY | Macaca+mulatta | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| PIG-TAILED_MACAQUE | Macaca+nemestrina | X | X | X | X | X | X | X |
| GOLDEN_HAMSTER | Mesocricetus+auratus | ~ | ~ | ~ | ~ | ~ | ~ | ~ |
| COOKS_MOUSE | Mus+cookii | X | X | X | X | X | X | X |
| AFRICAN_PYGMY_MOUSE | Mus+minutoides | X | ~ | X | X | X | X | X |
| MOUSE | Mus+musculus | ✔ | ✔ | ✔ | ✔ | ✔ | ~ | ✔ |
| SHREW_MOUSE | Mus+pahari | X | ~ | X | X | X | X | X |
| ROCK-LOVING_MOUSE | Mus+saxicola | X | X | X | X | X | X | X |
| WESTERN_MEDITERRANEAN_MOUSE | Mus+spretus | X | ~ | X | X | X | ~ | ~ |
| FERRET | Mustela+putorius+furo | ✔ | ✔ | ~ | ✔ | ✔ | ✔ | ✔ |
| AMERICAN_MINK | Neogale+vison | X | X | X | X | ~ | X | X |
| RAINBOW_TROUT | Oncorhynchus+mykiss | X | ~ | X | X | ✔ | X | X |
| DUCK-BILLED_PLATYPUS | Ornithorhynchus+anatinus | X | X | X | X | ~ | X | X |
| RABBIT | Oryctolagus+cuniculus | ~ | ✔ | ✔ | ✔ | ✔ | ✔ | ~ |
| SHEEP | Ovis+aries | ✔ | ✔ | X | ✔ | X | ✔ | ✔ |
| CHIMPANZEE | Pan+troglodytes | ✔ | ✔ | ✔ | ✔ | X | X | X |
| OLIVE_BABOON | Papio+anubis+anubis | X | X | X | X | X | X | X |
| SUMATRAN_ORANGUTAN | Pongo+abelii | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| BORNEAN_ORANGUTAN | Pongo+pygmaeus | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ |
| RAT | Rattus+norvegicus | X | X | X | X | ~ | ~ | ~ |
| BLACK_RAT | Rattus+rattus | X | X | X | X | X | X | X |
| ATLANTIC_SALMON | Salmo+salar | X | X | X | X | ~ | X | X |
| PIG | Sus+scrofa | X | ✔ | ~ | X | ✔ | ✔ | ✔ |
| SIAMANG | Symphalangus+syndactylus | X | ✔ | X | X | X | X | X |
| DOLPHIN | Tursiops+truncatus | ✔ | X | ✔ | ✔ | X | X | X |
| ALPACA | Vicugna+pacos | X | X | X | X | ~ | X | X |

Note the symbols:
* ✔ = `stitchr` eligible (i.e. >= 1 leader, V, J, and C available for a given locus)
* ~ = some data present, but `stitchr` ineligible 
* X = no data currently available

Also note:
* Some subspecies of above-listed species have been ignored
* Some species appear to have no sequences for any of the listed: these are generally species which only have some partial constant region sequences available (i.e. some exons) in IMGT

This table is produced using the `species` mode, to be run periodically in the maintenance of the repo. This mode takes as input two FASTA files, produced by getting the contents of the `-a/--get_all` flag, and the `-m archive` mode, e.g.:

```
IMGTgeneDL -m species \
  --all_fasta 2026-12-13_202650-7_IMGT-GENEDB_ungapped_allP.fasta \
  --archive_fasta IMGTgeneDL-SupplementarySequences-nt.fasta 
```

This then goes through and looks to see which species are present and which loci represented, and (in reference to the existing `species.tsv` file) outputs an updated TSV. Note that as the archive mode only downloads leader and constant region data for the species already present in its table, in order to get a fully accurate table any newly-added entries must be added to the `species.tsv` table, before re-running the archive and species mode again.

## Notes

### Constant region sequence downloading

The architecture of the loci differs a little between the genes and across species, which the IMGT nomenclature has specific terms to cope with. However the URL based searching (or FASTA filtration in `stitchr` mode) in this script requires provision exact **exon names** for each species. However this presents an issue for constant regions, as these vary.

By default, `IMGTgeneDL` assumes the following exon configurations for each locus:

* **TRAC**: EX1+EX2+EX3+EX4UTR
* **TRBC**: EX1+EX2+EX3+EX4
* **TRGC**: EX1+EX2+EX3
* **TRDC**: EX1+EX2+EX3+EX4UTR
* **IGHM**: CH1+CH2+CH3+CH4
* **IGHD**: CH1+H1+H2+CH2+CH3
* **IGHA1**: CH1+H-CH2+CH3
* **IGHA2**: CH1+H-CH2+CH3
* **IGHG1**: CH1+H+CH2+CH3
* **IGHG2**: CH1+H+CH2+CH3
* **IGHG3**: CH1+H1+H2+H3+H4+CH2+CH3
* **IGHG4**: CH1+H+CH2+CH3
* **IGHE**: CH1+CH2+CH3+CH4
* **IGKC**: CL
* **IGLC**: CL

(Note, `IMGTgeneDL` also attempts to download the membranous equivalent of each of the IGH constant regions, by also appending +M1+M2 exons, or +M for IGHA. These versions get '_M' appended to their allele name.)

However requesting these complete exon arrangements automatically from IMGT often fails to produce a complete pre-spliced sequence, even when the correctly annotated individual exons appear to be present in the database. As such `IMGTgeneDL` instead downloads each exon individually and concatenates the sequences into complete constant regions as per the relevant exon orders. (This explains why '?' characters appear in the FASTA headers for constant region sequences, as this script doesn't re-calculate the relevant fields for assembled sequences, e.g. start/stop position in germline references.)

Alternative exon arrangements, as are common in gamma chain constant regions, can be specified in the `c-region-variant-configs.tsv` file (which can be viewed by using the `--print_c_variants` flag, `IMGTgeneDL -pc`. Note that in order to distinguish between potentially valid complete sequences from the same gene/allele combination but using a different arrangement of exons, `IMGTgeneDL` will append the non-standard characters to the end of the allele after an underscore. E.g. for humans, `TRGC2*05` will specify the default exon arrangement 'EX1+EX2+EX3', while `TRGC2*05_TR` will specify the sequence for 'EX1+EX2**T**+EX2**R**+EX2+EX3'.

Users should also take caution as sometimes IMGT gene annotations can err, resulting in sequences that will not combine together correctly downstream (e.g. in `stitchr`). The most common error I've noticed is that sometimes the 3' terminal residue of the J gene (which becomes the first nucleotide of the first constant region codon after splicing) can inappropriately be included at the 5' of the constant region sequence, leading to a potential frameshift. Note that if users are using variant C exon configurations for `stitchr` (see below), it is recommended that they inspect the `C-region-motifs.tsv` file after running this package (or `stitchrdl`), and pay attention to the final column: this field specifies an amino acid motif downstream of any in-frame stop codons in a constant region. Ordinarily, the only loci which should have a sequence here are TRAC and TRDC (those with a EX4UTR exon), and thus a TRBC or TRGC gene with an entry here can be suggestive of an annotation error. 

### IMGT FASTA headers

The IMGT header FASTA fields (as reported in the output of [GENE-DB](http://www.imgt.org/genedb/)) are:

```
The FASTA header contains 15 fields separated by '|':

1. IMGT/LIGM-DB accession number(s)
2. IMGT gene and allele name
3. species
4. IMGT allele functionality
5. exon(s), region name(s), or extracted label(s)
6. start and end positions in the IMGT/LIGM-DB accession number(s)
7. number of nucleotides in the IMGT/LIGM-DB accession number(s)
8. codon start, or 'NR' (not relevant) for non coding labels
9. +n: number of nucleotides (nt) added in 5' compared to the corresponding label extracted from IMGT/LIGM-DB
10. +n or -n: number of nucleotides (nt) added or removed in 3' compared to the corresponding label extracted from IMGT/LIGM-DB
11. +n, -n, and/or nS: number of added, deleted, and/or substituted nucleotides to correct sequencing errors, or 'not corrected' if non corrected sequencing errors
12. number of amino acids (AA): this field indicates that the sequence is in amino acids
13. number of characters in the sequence: nt (or AA)+IMGT gaps=total
14. partial (if it is)
15. reverse complementary (if it is)
```

#### Warnings file

`IMGTgeneDL` will produce a text file whenever it is run, either named or suffixed `IMGTgeneDLwarnings.txt`. This file contains the version information, terminal command used, and any warnings generated throughout the process. IMGT/GENE-DB release number and access date are used to prefix the data (unless running in `stitchr` mode, in which case this information is provided in the `data-production-date.tsv` file). It is recommended to check these files after running, and then keep these them with the output data to maintain data provenance and provide reproducibility information when publishing. 

##### Licensing notes

The code and documentation of this repo are provided under [an MIT license](https://raw.githubusercontent.com/JamieHeather/IMGTgeneDL/main/LICENSE). I am not affiliated with IMGT, and this tool is only shared to help the field to better make of use of IMGT data. As of 2026-06-01, [IMGT updated the licenses of their data](https://www.imgt.org/about/termsofuse.php):

> The IMGT® data are provided to both public and private users under the [CC BY-4.0](https://creativecommons.org/licenses/by/4.0/) license. For any use of IMGT® tools, please submit your request at the following contact : contact-imgt@igh.cnrs.fr. To support IMGT®’s ongoing development, updates, and operations, a financial contribution may be requested from users using the resource, excluding IMGT data. More specifically, this does not affect the CC BY 4.0 licence applicable to the IMGT® data and metadata.
> 
> IMGT® is an [ELIXIR Core Data Resource](https://elixir-europe.org/platforms/data/core-data-resources).

Note that prior to 2026-06-01 the provided licensing information on both their website and [in their publications](https://doi.org/10.1093/nar/gkab1136), was that:

> ... IMGT® software and data are provided to the academic users and NPO's (Not for Profit Organization(s)) under the [CC BY-NC-ND 4.0 license](https://creativecommons.org/licenses/by-nc-nd/4.0/). Any other use of IMGT® material, from the private sector, needs a financial arrangement with CNRS.

Therefore material downloaded using `IMGTgeneDL` prior to this date will not necessarily be subject to the new license.

Please TCR responsibly.
