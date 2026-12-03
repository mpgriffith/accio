# 🪄 Accio - Plasmid Analysis Tool
**Assembly-based Circular Contig Identification for Outbreaks**

[![DOI](https://img.shields.io/badge/DOI-10.1099%2Fmgen.0.001843-blue.svg)](https://doi.org/10.1099/mgen.0.001843)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg)](https://anaconda.org/bioconda/accio)
[![CI](https://github.com/mpgriffith/accio/actions/workflows/ci.yml/badge.svg)](https://github.com/mpgriffith/accio/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> *"Accio plasmids!"* — Summon plasmids from bacterial genome assemblies.

Accio identifies and assigns plasmids in clinical bacterial genome assemblies (short-, long-, or hybrid) using a custom plasmid reference database, combining BLAST, Mash, synteny, and optional read-coverage evidence.

---

## Installation

Accio and its core bioinformatics dependencies (`blast`, `mash`, `mummer4`, `samtools`, `bwa`, `minimap2`, `skani`, `ncbi-amrfinderplus`, `pling`, `plasnet`, `genomad`) are available on [Bioconda](https://anaconda.org/bioconda/accio):

```bash
# 1. Install Accio via Bioconda (or use `mamba` instead of `conda`)
conda create -n accio -c conda-forge -c bioconda accio
conda activate accio

# 2. Set up the companion MOB-suite environment and initialize databases (one-time)
accio setup-mob
conda run -n mob_suite mob_init
amrfinder -u
# Optional: only needed when using geNomad for novel plasmid classification
genomad download-database /path/to/genomad_db

# 3. Verify installation
accio check --tools
```

> [!NOTE]
> **Why is `accio setup-mob` needed?**
> Pling ($\ge$ 3.0) and Plasnet ($\ge$ 0.7) require `pandas >= 2.0`, whereas Bioconda's `mob_suite` pins `pandas <= 1.5.3`. Accio resolves this automatically by routing `mob_recon`, `mob_typer`, and `mob_cluster` calls to a dedicated `mob_suite` Conda environment—no manual activation needed. You can override the environment or binary directory with `--mob_env <name>` or `--mob_bin_dir <dir>`.

<details>
<summary><strong>Installing from source (development)</strong></summary>

```bash
git clone https://github.com/mpgriffith/accio.git
cd accio
conda env create -f environment.yml
conda activate accio
pip install -e .
```
Then run Step 2 (`accio setup-mob`, `mob_init`, `amrfinder -u`) and `accio check --tools` above.

</details>

---

## Usage

### `accio find` — Find and Assign Plasmids

```bash
# Assembly-only analysis
accio find assembly.fasta -d /path/to/database -o results

# With paired-end short reads
accio find assembly.fasta -r R1.fastq.gz R2.fastq.gz -d /path/to/database -o results -t 8

# With Oxford Nanopore long reads
accio find assembly.fasta -r nanopore.fastq.gz --minimap2 --mapping_preset map-ont -d /path/to/database -o results

# Skip novel plasmid classification (faster; skips geNomad/PLASMe and MOB-recon)
accio find assembly.fasta -d /path/to/database -o results --skip_novel_plasmids
```

**Key Options:**
- `-r, --reads`: Read files for coverage and gap-support analysis
- `--minimap2` / `--mapping_preset`: Use minimap2 (`sr`, `map-ont`, `map-pb`, etc.) instead of BWA
- `--min_identity` / `--min_coverage`: BLAST thresholds (default: `75`)
- `--min_score`: Minimum assignment score (default: `0.80`)
- `--min_blast_similarity`: Minimum BLAST similarity threshold (default: `85.0`)
- `--classifier`: Novel plasmid classifier (`genomad`, `plasme`, `both`, or `none`; default: `genomad`)
- `--genomad_db`: Path to geNomad database directory
- `--skip_novel_plasmids`: Skip novel plasmid classification and MOB-recon
- `-k, --keep_intermediate`: Retain intermediate files (including `{sample}_initial_plasmid_data.csv` candidate scores)
- `-t, --threads`: Number of threads (default: `4`)

---

### `accio create` — Build or Update a Plasmid Database

```bash
# Build database from plasmid FASTA file(s) or a directory
accio create plasmids/ -o my_database --recursive

# Build database directly from hybrid genome assemblies
# (filters for circular contigs with a replicon or MOB relaxase, and prefixes sample names)
accio create hybrid_assemblies/ -o my_database --hybrid -t 16

# Reuse a pre-computed Pling directory
accio create plasmids.fasta -o my_database --pling_dir /path/to/premade_pling

# Update an existing database with new sequences
accio create new_plasmids.fasta -o updated_database --update previous_database
```

**Key Options:**
- `--hybrid`: Preset for hybrid assemblies (enforces `--check_circular`, replicon/relaxase filtering, and sample-name contig prefixing)
- `--check_circular`: Keep only circular contigs (header tags or terminal overlaps)
- `--skip_replicon_filter` (alias `--no_plasmid_check`): Keep all input sequences without requiring PlasmidFinder/MOB replicon or relaxase hits
- `--min_length` / `--max_length`: Sequence length bounds in bp (defaults: `10000`–`1000000`)
- `--cluster_threshold`: `skani` ANI percentage threshold for representative clustering (default: `99.95`)
- `--no_clustering`: Skip `skani` clustering and retain all sequences
- `--pling_dir`, `--containment_distance`, `--skip_edit_dcj`, `--run_edit_dcj`: Pling community options
- `--update`: Update an existing Accio database while tracking previous `pling_type` labels
- `--metadata`, `--deduplicate`, `--validate_sequences`, `--recursive`, `-t/--threads`

---

### Other Subcommands

```bash
# Run across multiple assemblies in parallel and collate into summary_report.csv
accio multi -a assemblies_dir/ -d /path/to/database -o multi_results -t 16

# Collate results from existing runs (optionally remapping pling_types to an updated DB)
accio collate "results/*/*_plasmids_chosen.csv" -o summary_report.csv -d /path/to/updated_db

# Query a plasmid database by ID, pling_type, community, or replicon
accio query /path/to/database --replicon_type IncFII

# Verify external tools and/or database files
accio check --all --databases /path/to/database
```

---

## Output Files

**`accio find`**
- `{sample}_plasmids_chosen.csv` — Assigned reference plasmids (and novel plasmids) with scores, replicons, and AMR genes
- `{sample}_contig_data.csv` — Per-contig assignment, coverage, and classification summary
- `{sample}_plasmid_{pling_type}_contigs.fasta` — Contig FASTA per assigned plasmid
- `{sample}_novel_plasmid_contigs.fasta` — Unassigned contigs classified as novel plasmids
- `{sample}_initial_plasmid_data.csv` — Full candidate plasmid score breakdown (saved with `-k / --keep_intermediate`)

**`accio create`**
- `plasmidDB.fasta` & `plasmidDB_info.csv` — Representative plasmid sequences and combined metadata (skani clusters, Pling communities/subcommunities, replicons, MOB-suite typing, AMR genes)
- `plasmidDB.*` & `plasmidDB.fasta.msh` — BLAST and Mash indexes
- `PlasmidFinder.*` & `repetitive.dna.fas.*` — Replicon and repetitive-element BLAST databases
- `database_stats.txt` — Summary statistics

---

## Algorithm Overview

1. **Sequence Analysis**: Aligns contigs against the reference database via BLAST, Mash, and Nucmer, annotates replicons (PlasmidFinder), repetitive elements, and AMR genes (AMRFinderPlus), and optionally runs geNomad/PLASMe for novel plasmid detection.
2. **Read Analysis (Optional)**: Maps short (BWA) or long (minimap2) reads to calculate contig copy number and read-coverage support across alignment gaps.
3. **Scoring & Assignment**: Combines BLAST identity/coverage, Mash k-mer similarity, synteny conservation, length compatibility, and optional read gap support; greedily assigns highest-scoring plasmids first while allowing repetitive contigs to be shared across plasmids.

---

## Running Tests

```bash
pip install -e ".[test]"
pytest -v
```

## Citation

If you use ACCIO in your research, please cite:

> [Raabe NJ, Griffith MP, Rangachar Srinivasa V, Waggle KD, Sundermann AJ, Pless LL, Snyder GM, Brooks MM, Van Tyne D, Harrison LH. ACCIO: an assembly-based tool enabling plasmid detection. Microb Genom. 2026 Oct;12(10). doi: 10.1099/mgen.0.001843. PMID: 42932221.](https://doi.org/10.1099/mgen.0.001843)

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

---

_“The truth." Dumbledore sighed. "It is a beautiful and terrible thing—and should therefore be treated with great caution.”—Harry Potter and the Sorcerer's Stone._
