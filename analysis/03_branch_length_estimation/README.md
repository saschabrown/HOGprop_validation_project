# Stage 03 · Branch-length estimation

## Folder guide (added 2026-12-02)

**Purpose.** Give every pruned Stage 02 tree branch lengths, keeping its topology fixed. Step record 9 (`docs/steps/09_branch_length_estimation.docx`). Status: protein FASTAs and MAFFT alignments done for all 29,137 HOGs on GenomeDK (2026-12-01); IQ-TREE fitting not started (see `docs/plans/IQTREE_readiness_and_models_2026-12-01.pdf` and `software/iqtree/README.md`).

### Notebooks (`notebooks/`)

| Notebook | What it does | Inputs | Outputs |
| --- | --- | --- | --- |
| `Write_HOG_FASTAs.ipynb` | Writes one protein FASTA per pruned HOG, in `members.tsv` order and labelled by `protId`. Takes the sequences from the original FastOMA root-HOG FASTAs. Repeated runs verify existing files instead of overwriting; unresolved members and conflicting files are reported. Standard library only. | Stage 02 `results/pruned_export/hogs/<bin>/HOG_*/members.tsv`; Stage 01 `results/20261105_101624_7305523/RootHOGsFasta/HOG*.fa.gz` | `sequences.protId.faa` beside each `members.tsv` (in the Stage 02 HOG folder); a run report in Stage 03 `results/` (`inputs.txt`, `families.tsv`, `unresolved.tsv`) |
| `MAFFT_align_HOGs.ipynb` | The explained, step-by-step version of the alignment, used for the single-HOG pilot. Checks the input FASTA against `members.tsv`, runs MAFFT FFT-NS-2 (`--amino --anysymbol --retree 2 --maxiterate 0`), and checks the alignment (same names and order, equal row lengths, degapped rows equal the input). `MAFFT_TASK` = `pilot` / `plan` / `shard` / `collect`. | `sequences.protId.faa` + `members.tsv` per HOG; MAFFT from `software/mafft/env` | its own run folder in `results/` (`alignments/`, `logs/`, `ledgers/`, `provenance.json`; never writes into Stage 02) |

### Scripts (`scripts/`): approved exception (Sascha, 2026-12-01)

- `align_hogs_mafft.py`: the full run. `plan` scans `pruned_export/hogs/*/HOG_*`, picks the single `*prot*.faa` per HOG, balances HOGs over N batches (by proteins²) and creates `results/mafft_fftns2_<date>_<id>/` with `batches.tsv` and `provenance.json`; `run --batch I` aligns one batch and writes `<input stem>.fftns2.aln.faa` (e.g. `sequences.protId.fftns2.aln.faa`) **into each HOG folder**, never overwriting, with a ledger row per HOG; `collect` merges ledgers and lists failures in `needs_attention.tsv`. Same MAFFT options and checks as the notebook.
- `align_hogs_mafft.sh`: Slurm array wrapper (array 0-299%50, 4 CPUs, 32 GB, 12 h, account `evomics_projects`); activates `software/mafft/env` and runs `align_hogs_mafft.py run` for one batch. Needs `RUN_DIR`.

### Simplified scripts (2026-12-08, replace the two above for future runs)

Method follows the reference project (`working_directory/reference_alignment/job_alg.txt`: `mafft <HOG>.fa > <HOG>.mft`, MAFFT default FFT-NS-2), plus `--anysymbol`, because without it MAFFT stops with no output on sequences containing U or O.

- `make_mafft_commands.py`: counts proteins per HOG, ranks HOGs largest first and writes `results/mafft_commands/` → `hog_sizes.tsv`, `job_mafft.txt` (one `mafft --anysymbol sequences.protId.faa > sequences.protId.mft` per HOG) and `batch_cmd.txt` (one line per Slurm task; the largest HOGs run alone, small HOGs are grouped, by proteins² work). Usage: `python make_mafft_commands.py [n_batches=300]`; it prints the `--array` range.
- `job_mafft.sh`: Slurm array in the reference `job_batch.sh` style (1 CPU, 8 GB, 48 h, `--array=0-297%50`); runs line task+1 of `batch_cmd.txt`. MAFFT messages go to the Slurm output files.

### Runs

- Full run on GenomeDK: run folder `results/mafft_fftns2_2026-12-01__1u6e7pq` (on GenomeDK), MAFFT v7.526, 300 batches. `collect`: 29,137 planned, 29,137 aligned, 0 need attention. Largest HOG HOG_00012923 (20,385 proteins) took 18 min 27 s, ≈6.6 GB. Evidence pasted by Sascha (changelog 2026-12-01 17:21).
- The Stage 03 `results/` and `data/` folders are empty on the laptop.
- The checks are technical (alignment faithful to the input), not a quality assessment. The HOG_00000001 pilot alignment was 94% gaps; trimming is an open decision.

Environment: `environments/stage03_mafft.yml` (MAFFT from Bioconda, installed at `software/mafft/env`); lock file pending.

---

## Earlier notes (kept as written)

Planned inputs are the Stage 02 pruned OrthoXML and Stage 01 RootHOG FASTAs from the same original FastOMA run. The pilot pairs retained tips with sequences by internal gene ID, verifies protein names, and records tip and rooted-edge mappings. Alignment, fixed-topology fitting, and unary-edge length allocation remain pending. See [IQ-TREE](../../software/iqtree/README.md).
