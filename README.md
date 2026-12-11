# 3D-model

A pipeline that builds a **Chrom3D** 3D genome model from a Hi-C `.cool` file. It was written for *Leishmania* (LmxM379c, 5 kb beads, ~5 µm nucleus) on a SLURM cluster (Compute Canada / Alliance).

Starting from the Hi-C map, the pipeline finds significant intra- and inter-chromosomal contacts (NCHG plus FDR filtering), maps them onto 5 kb beads, adds known loops weighted by their contact counts, writes a gtrack file and runs Chrom3D.

## Files

| File | What it does |
|---|---|
| `RUN_chrom3D_extented_bead_fdr_filter.sh` | **Main pipeline** (SLURM job), steps 1–11 below |
| `chromo3D_job.sh` | SLURM job that runs Chrom3D on the final gtrack and writes the `.cmm` model |
| `makeGtrack_all_chr_with_loopwight.py` | Builds the gtrack from significant contacts + known loops. Loop edges get their pixel-count weight and other significant edges get `.` (no distance constraint). |
| `processing_scripts/NCHG_fdr_oddratio_calc.py` | Multiple-testing correction of NCHG output; keeps contacts with log2(obs/exp) ≥ cutoff and FDR ≤ cutoff |
| `processing_scripts/makeGtrack.py` | Builds a basic gtrack (no weights) from significant contacts and a bead/domain BED |
| `processing_scripts/cap_chr_end.py` | Trims contact coordinates that run past the chromosome end (reads stdin, needs a chrom sizes file) |
| `processing_scripts/make_diploid_gtrack.py` | Duplicates every chromosome as `_A` / `_B` copies for a diploid model |

`NCHG_fdr_oddratio_calc.py`, `makeGtrack.py`, `cap_chr_end.py` and `make_diploid_gtrack.py` come from the Chrom3D preprocessing scripts.

## Pipeline steps

1. Dump the `.cool` file to pixels (`cooler dump --join`)
2. Get chromosome boundaries
3. Extend partial end bins to the full bin size, scale their counts, remove self-contacts
4. Define beads from the extended pixels
5. Split contacts into intra- and inter-chromosomal
6. Intra NCHG (`-m` minimum distance) + FDR filter
7. Inter NCHG (`-i`) + FDR filter
8. Map significant contacts onto beads
9. Merge intra + inter contacts; report telomeric contacts
10. Build the gtrack (adds known loops with weights)
11. Submit `chromo3D_job.sh` to run Chrom3D

## Requirements

- SLURM cluster with modules `python/3.11`, `chrom3d`, `bedtools`
- Python packages: `cooler`, `statsmodels`
- **NCHG** binary from the Chrom3D preprocessing scripts (`NCHG_hic`), compiled and placed at `processing_scripts/NCHG_hic/NCHG`. It is not included in this repo.
- Input files in the run folder: your `.cool` file and `Known_loop.bed` (6 columns: `chr1 start1 end1 chr2 start2 end2`, using bead coordinates)

## How to run

1. Put your `.cool` file and `Known_loop.bed` in this folder.
2. Edit the **CONFIGURATION** section of `RUN_chrom3D_extented_bead_fdr_filter.sh`:
   - `COOL_FILE`: your `.cool` file name
   - `BIN_SIZE`: the resolution you want (it must match the `.cool` resolution)
   - NCHG / FDR settings: `INTRA_MIN_DIST`, `FDR_METHOD`, `LOG_RATIO`, `FDR_THRESH`
3. Edit the `#SBATCH` lines in both `.sh` files (account, job name, time, memory, CPUs) to suit your cluster allocation.
4. Submit:
   ```bash
   sbatch RUN_chrom3D_extented_bead_fdr_filter.sh
   ```

### Chrom3D settings (`chromo3D_job.sh`)

| Flag | Value | Meaning |
|---|---|---|
| `-r` | 2.5 | Nucleus radius (≈ 5 µm *Leishmania* nucleus) |
| `-y` | 0.15 | Step size |
| `-n` | 3000000 | Number of iterations |
| `-l` | 3000 | Print a model every 3000 iterations |
| `--printmodels` | | Write the intermediate models (the trajectory) |

### Standalone helpers

```bash
# Gtrack with weighted loops
python3 makeGtrack_all_chr_with_loopwight.py D0_bead_interactions.fdr.all.sig Known_loop.bed pixels_extended.tsv out.gtrack

# FDR filter on NCHG output
python3 processing_scripts/NCHG_fdr_oddratio_calc.py in.NCHG.out fdr_bh 2 0.01 > out.sig

# Trim contacts to chromosome ends
cat contacts.bedpe | python3 processing_scripts/cap_chr_end.py chrom.sizes > capped.bedpe

# Diploid gtrack
python3 processing_scripts/make_diploid_gtrack.py haploid.gtrack > diploid.gtrack
```

## Notes before running

- The chromosome prefix `LmxM379c_chr.` and the total of 6417 beads (used for the coverage % in steps 6–7) are set for *Leishmania*. Change them for another genome.
- In step 10, the pipeline also calls `makeGtrack_all_chr_2.py`, which is not in this repo. The weighted gtrack comes from `makeGtrack_all_chr_with_loopwight.py` (`your_final_withloop.gtrack`).
- `chromo3D_job.sh` reads `LmxM379c_all_chr_cis200000.gtrack`. Point it at the gtrack you want to model.
- The bead counts at the end of step 10 and in the final summary read `D0_bead_interactions.fdr.gtrack` and `model_fdr.err`. Update those names to match your output files.

