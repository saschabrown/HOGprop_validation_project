# MAFFT

Used by Stage 03 [`MAFFT_align_HOGs.ipynb`](../../analysis/03_branch_length_estimation/notebooks/MAFFT_align_HOGs.ipynb) to align each pruned HOG (mode FFT-NS-2: `--amino --anysymbol --retree 2 --maxiterate 0`, chosen by Sascha on 2026-12-01 after FFT-NS-i proved too slow on HOG_00000001).

MAFFT is installed from Bioconda as a Conda environment **inside this folder** (`software/mafft/env/`), so the path is the same on the laptop and on GenomeDK. The environment folder holds executables and is ignored by Git; only the recipe is versioned: [`environments/stage03_mafft.yml`](../../environments/stage03_mafft.yml).

## Install (laptop first, then GenomeDK)

Run in a terminal, from the repository folder (`HOGprop_validation_project`):

```bash
conda env create -p software/mafft/env -f environments/stage03_mafft.yml
conda activate ./software/mafft/env
mafft --version
```

On the laptop, after the first install, pin the exact versions so GenomeDK gets the same MAFFT:

```bash
conda env export -p software/mafft/env --no-builds > environments/stage03_mafft.lock.yml
```

On GenomeDK, after pulling the repository, create the environment from the lock file instead:

```bash
conda env create -p software/mafft/env -f environments/stage03_mafft.lock.yml
```

The notebook records the MAFFT version of every run in `provenance.json`, and shard jobs refuse to run with a different version than the plan.

Reference: Katoh K, Standley DM (2013) MAFFT Multiple Sequence Alignment Software Version 7. Mol Biol Evol 30:772–780. https://mafft.cbrc.jp/alignment/software/
