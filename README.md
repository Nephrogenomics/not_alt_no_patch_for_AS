# No ALT, no patch — capture references for nanopore adaptive sampling

Code, target BED files and emulation results of **"No alt, no patch: ALT contigs in the capture reference
deplete coverage under nanopore adaptive sampling."**

Oxford Nanopore adaptive sampling (AS) decides in real time whether to keep or eject each nascent
read by aligning its first few hundred bases against a **capture reference**. A read ejected at that
point is physically lost. A read that is kept is sequenced to full length and is then re-aligned
downstream on the analysis reference, whatever the capture reference said about it.

Two questions must therefore be kept apart:

| | What decides it | Reversible? | Metric here |
|---|---|---|---|
| **Capture** | capture reference + target BED + decision rule | no — the molecule is gone | `keep_rate` |
| **Placement** | alignment reference | yes — re-align | `placement_ok` |

## What this repo contains

```
code/as_emulate.py           emulator: several capture references x decision rules x best_n x prefix length
code/patch_divergence.py     per-contig alignment to the primary region, 10-kb divergence windows
code/run_p14.sh, run_p14_patches.sh   hg38.p14 drivers (gene level; per-patch, Figure 7)
code/fig7_patches.py         manuscript Figure 7
code/fig6_emulation.py       manuscript Figure 6
code/project_bed.py          lift a primary BED onto the ALT / fix / novel contigs (projected BED)
code/run_projected_bed.sh, summarize_projbed.py   projected-BED emulation (results/projbed_*)
code/clinical_genes.py       disease genes (GenCC, ACMG SF v3.3) among the genes predicted to lose reads
code/run_fulllen.sh, fulllen_alt_aware.py   whole long reads outside adaptive sampling (results/fulllen_genes.tsv)
code/run_shortread.sh, shortread_compare.py   short paired reads, minimap2 and bwa-mem ALT-aware (results/shortread_genes.tsv)
code/make_alt_gene_bed.py    genes of the primary assembly that have an ALT / HLA / fix-patch counterpart
code/as_altmapping_demo.py   legacy (V13 Figs. 2 and 5): primary-hit rule only
code/build_t2t_patch_and_run.sh  legacy T2T + patch driver (see caveats below)
data/CKD_SU_V6_no_alt.bed    study capture panel, primary-only
data/CKD_SU_V6_plus_alt.bed  same panel + the ALT intervals of an HLA-aware panel
data/loci_mhc.bed            MHC loci + a non-MHC chr6 control used for the emulation
results/emu_mhc_*            emulation output (summary TSV, figure)
cohort/, figures/            cohort statistics and manuscript figures (see the map below)
bed/                         clinical capture BEDs
requirements.txt             Python packages (versions used)
run.sh                       one-command reproduction from hs38DH.fa
```

## Manuscript map

Every figure, table and cohort number of the manuscript, and the script that produces it. The cohort
scripts read the coded Additional files of the article, which are not copied here: pass the folder that holds
them (`Additional_file_N_*`); no sequence data are needed
except where stated.

| Manuscript item | Script | Input |
|---|---|---|
| Figure 1 | `figures/fig1_observation.py <supp dir> <out dir>` | Additional file 2 |
| Figure 2 | IGV 2.18.2, batch script `figures/fig2_igv.batch` (region BAM not distributed; SA, MM, ML and MN tags removed), then `figures/fig2_svg_to_pdf.py` (IGV's SVG snapshot to a vector PDF, track names shortened, text not clipped; needs rsvg-convert), then `figures/fig2_relayout.py` (depth track enlarged, titles and depth axis redrawn; alignments unchanged) | CRAM of P049, C2-CFB and CD46 regions |
| Figure 3 | `figures/fig3_reference_change.py <supp dir> <out dir>` | Additional file 2 |
| Figure 4 | `figures/fig4_locus_depth.py <supp dir> <out dir> [capture BED]` | Additional file 4, `bed/CKD_SU_V6_no_alt.bed` |
| Figure 5 | `figures/fig5_read_length.py <supp dir> <out dir>` | `data/fig5_reads.tsv`, `data/fig5_read_lengths.tsv`, Additional file 5 |
| Figure 8 | `figures/fig8_real_reads.py results/realreads_p14_genes.tsv results/fulllen_mapq_genes.tsv <out stem>` | `results/realreads_p14_genes.tsv` (from `cohort/realign_p14/`, sequence data not public), `results/fulllen_mapq_genes.tsv` |
| Additional file 8 | `cohort/realign_p14/` (`results/realreads_p14_genes.tsv`) | per-sample CRAM (not public), hg38.p14 FASTA |
| Additional file 9 | `cohort/realign_p14/hla_prep.sbatch`, `hla_array.sbatch`, then `hla_summarise.py` (`results/realreads_hla_by_gene.tsv`, `results/realreads_hla_reads.tsv`) | per-sample CRAM (not public), hg38.p14 FASTA |
| Additional file 3, Table S6 (allele balance) | `cohort/allele_balance/` (`results/allele_balance_summary.txt`) | per-sample CRAM (not public) |
| Figure 6 | `code/fig6_emulation.py` | `results/emu_mhc_summary.tsv` (from `run.sh`) |
| Figure 7 | `code/fig7_patches.py`, via `code/run_p14_patches.sh` | hg38.p14 FASTA (`results/fig7_patches*`) |
| Graphical abstract | `figures/graphical_abstract.py <out dir>` | numbers of the manuscript |
| Additional file 3, Figure S1 | `figures/figS1_cohort_flow.py <supp dir> <out dir> [gm]` | Additional file 2 |
| Additional file 3, Figure S2, Additional file 3, Table S5 | `figures/figS2_run_logs.py <out dir>` | `data/tableS5_run_logs.tsv` (MinKNOW sequencing summaries and adaptive-sampling logs of 18 libraries, summarised per coded library) |
| Tables 1 and 2, Additional file 1 (written as `Additional_file_1.csv`) | `cohort/rebuild_from_sample_index.py <supp dir> [out dir]` | Additional file 2 and 5 |
| Statistical tests (Figures 1 and 3, Table 2 A vs B, Additional file 3, Table S2, run-date OR) | `cohort/compute_statistics.py <supp dir>` | Additional file 2 |
| Depths and per-locus ratios from the sequence data | `cohort/reproduce_no_alt_no_patch.py` | per-sample gVCF and CRAM (not public) |
| MinKNOW rejections (Additional file 3, Table S3) | `cohort/endreason_analysis.py <run-report dir> <sample key> <Additional file 2>` | run reports joined to read identifiers (not public) |
| Additional file 6, clinical reach of the loss | `code/run_p14.sh`, `code/p14_gene_keep.py`, then `code/clinical_genes.py --af6` | hg38.p14 FASTA, GenCC export, ACMG SF list |
| Additional file 10, emulation with the short-read preset | `code/run_p14_sr.sh`, then `code/p14_sr_compare.py` | work/p14 written by `code/run_p14.sh`, Additional file 6 |
| Additional file 11, real read starts against MinKNOW records | `cohort/read_starts/read_starts.sbatch` | CRAM files and per-read run records (not public) |
| Additional file 7 | `code/run_projected_bed.sh`, `code/summarize_projbed.py` (tables joined from `results/projbed_*`) | hg38.p14 FASTA |

**MHC-wide depletion index** (Table 2; column `MHC_index_mean_depth` of Additional file 2): per sample, the
median of the four MHC ratios `fold_CFB`, `fold_C2`, `fold_HLA_classI` and `fold_HLA_classII`, each divided by
`fold_C3_CD46`.

`data/fig5_reads.tsv` gives the coded coordinates and lengths of the reads of the C2-CFB window of P110 and P108
(the pair of Figures 4 and 5), without sequence or CIGAR.

### Target BED files (`bed/`)

The clinical capture BEDs, as archived and loaded on the instruments. They are kept byte for byte:
some contain blank or tab-only lines, CRLF line endings or an empty name column, which MinKNOW
accepted. `Twist_5000_custom.bed` and `adaptive_ORKID_v2b.bed` are deposited under neutral names, because
their original names could identify a person; the coded sample index uses the same neutral names.
`adaptive_ORKID_v2b.bed` is the archived file taken to be the BED named in the run records, which do not
keep a copy of the BED.
The run records name `CKD_SU_V6_X.bed` for one sample, and two archived versions of it exist, both
deposited in `bed/CKD_SU_V6_X_candidates/`. They carry the same two ALT intervals, so the ALT status
of that sample does not depend on which one was loaded. `CKD_v8_plus_ISGF3.merged.bed` (CKD_V8 generation
extended to the ISGF3 genes, 76 Mb, no ALT interval) was used for two samples captured against
`GRCh38_chr_noAlt.fa`.

No human sequencing data are distributed. Reads are simulated from the reference (ground truth by
construction), or taken from a public whole-genome ONT BAM with `--reads-bam`.

## Decision rules (`code/as_emulate.py`)

MinKNOW's built-in AS algorithm, used for the clinical runs, is not public. readfish (Payne et al.
2021) is. We therefore never call one rule "the" AS rule:

| rule | keep the read when … | corresponds to |
|---|---|---|
| `primary` | the **primary** alignment overlaps a target interval | hypothesis for MinKNOW |
| `readfish` | `single_on` or `multi_on`: the end coordinate (`r_en` on +, `r_st` on −) of **any** alignment returned by mappy is in a target, as in readfish `make_decision()`; no MAPQ filter | readfish, documented TOML (`multi_on = "stop_receiving"`) |
| `mapqN` | primary in target **and** MAPQ ≥ N | stricter hypothesis |

`readfish` depends on how many secondary alignments mappy returns, so `--best-n` takes a list.

The predicted relative depth is `k + (1 − k) · L_ej / L_full`. Here k is the keep-rate, L_ej the length
of an ejected stub and L_full the full read length. Unmapped prefixes count as ejected.

## Key results (simulated, 1,000 molecules per locus, 400-b prefixes, 5 % error)

Keep-rate by capture reference and rule (`results/emu_mhc_summary.tsv`):

| locus | noalt | hs38DH primary | hs38DH readfish (best_n 5 / 20) | hs38DH mapq1 | ALT only, primary | HLA only, primary |
|---|---|---|---|---|---|---|
| CFB | 1.00 | **0.23** | 0.94 / 1.00 | 0.06 | 0.23 | 1.00 |
| C2–CFB block | 1.00 | 0.25 | 0.94 / 1.00 | 0.03 | 0.25 | 1.00 |
| C4A–C4B | 1.00 (mapq1: 0.24) | 0.34 | 0.96 / 1.00 | 0.06 | 0.34 | 1.00 |
| HLA-A | 1.00 | 0.38 | 0.76 / 0.94 | 0.28 | 0.91 | 0.39 |
| HLA-DRB1 | 1.00 | 0.12 | 0.75 / 1.00 | 0.01 | 1.00 | 0.13 |
| chr6 control | 1.00 | 1.00 | 0.99 | 1.00 | 1.00 | 1.00 |

What this shows:

1. **Class III (CFB, C2, C4) is depleted by the 7 MHC ALT haplotypes only.** The 525 HLA contigs
   have no effect there. HLA-DRB1 is depleted by the HLA contigs only, and HLA-A mostly by them.
2. **readfish's documented rule would not reproduce the depletion.** The read keeps a secondary
   alignment on primary chr6, which gives `multi_on`, so it is kept. With best_n = 20 the read is
   rescued completely.
3. **Only the `primary` rule fits both observations in the cohort:**
   - Under hs38DH, CFB reads are ejected: in the cohort 75 % of CFB reads are shorter than 1 kb,
     against 77 % of prefixes ejected in the emulation. This rules out readfish-like `multi_on`.
   - Under the alt-free reference, C4A–C4B reads are *not* ejected: median 6.1 kb, 4 % below 1 kb
     (Additional file 5), although 76 % of C4 prefixes have MAPQ 0 on the alt-free reference
     because C4A and C4B are paralogous. This rules out a MAPQ gate.
4. Predicted depth under `primary` is 0.31, against 0.22–0.23 observed. It is the same order of
   magnitude, not an exact match.

## Genome-wide extension

```bash
# loci = protein-coding genes overlapping an ALT/HLA/fix counterpart present in the capture reference
python3 code/make_alt_gene_bed.py --gtf gencode.v44.annotation.gtf.gz \
    --alt-file hs38DH.fa.alt [--locations hg38.p14.fixLocations.txt.gz] --fai hs38DH.fa.fai \
    [--genes clinical_genes.txt] --flank 2000 --out loci_alt_genes.bed
# capture references in full; target BED = the same genes
python3 code/as_emulate.py --ref noalt=GRCh38_no_alt.fa --ref hs38DH=hs38DH.fa [--ref hg38p14=hg38.p14.fa] \
    --target-bed loci_alt_genes.bed --loci-bed loci_alt_genes.bed --simulate 200 \
    --prefix-len 400 --best-n 5,20 --threads 16 --index-dir idx --out results/emu_genome
```

Whole-genome indexes need about 8–10 GB of RAM each. `--reads-bam` with a public ONT WGS
(e.g. HG002) replaces simulated reads with real haplotypes.

## "No patch": UCSC hg38.p14 (`code/run_p14.sh`)

```bash
bash code/run_p14.sh hg38.p14.fa.gz fixLocations.txt.gz altLocations.txt.gz gencode.v38.annotation.gtf.gz hs38DH.fa.fai
```

The run splits hg38.p14 into the primary assembly, the 261 GRCh38 ALT contigs, 166 GRC fix patches and
90 novel patches. A patch is any `*_alt` contig absent from hs38DH. It then emulates capture against
the primary assembly alone, the primary plus each class, and the full p14. The loci are the 1,673
protein-coding genes (GENCODE v38, ± 2 kb) that overlap a counterpart contig, each with 1,000
molecules (`N=1000`, seed 20261219; a first run used 100). The target BED is the same genes in primary coordinates. Results:
`results/emu_p14_summary.tsv` and `results/p14_gene_keep.tsv` (one row per gene; reads simulated
from the primary sequence; `code/p14_gene_keep.py` adds the Wilson 95 % interval of each keep-rate, about 3 points on
either side).

A contig identical to the primary sequence gives a keep-rate of 0.5, and 783 genes fall between 0.45 and 0.55 under
hg38.p14. A count of genes "below 0.5" therefore depends on the draw: 358 genes changed side between the run with 100
molecules and the run with 1,000, against 33 at 0.8. Genes are counted below 0.55 and below 0.8.

Number of genes under the primary-hit rule (in brackets, genes whose whole interval is below 0.8):

| capture reference | genes < 0.55 | genes < 0.8 |
|---|---|---|
| primary only | 4 | 15 [15] |
| + 261 ALT | 485 | 729 [721] |
| + 166 fix-patch contigs (164 patches, two in two versions) | 511 | 710 [696] |
| + 90 novel patches | 133 | 236 [230] |
| hg38.p14 (all) | 1,101 | 1,511 [1,483] |

- **Fix patches deplete as much as ALT contigs do.** A fix patch is a near-identical copy of a
  primary region, so the primary hit falls on it about half the time: the median keep-rate is 0.51
  for the 666 genes under a fix patch only.
- **Genes on the study panel (CKD_SU_V6) that would be hit under hg38.p14**, with keep-rate under the
  patch class alone:
  - *ADAMTS13* (fix, 0.52);
  - *CFH* 0.70, *CFHR2* 0.60, *CFHR4* 0.62, *CFHR5* 0.63 and *F13B* 0.49 (novel patch over the RCA
    cluster);
  - *ACTN4* (0.50), *WDR73*, *PTEN*, *SDHB*, *NLRP3*;
  - in addition to the MHC.
- **The readfish rule (best_n 5) keeps almost every gene**: median keep-rate 1.00 under hg38.p14, and
  every panel gene listed above at 0.99-1.00. The 36 genes still below 0.8 lie in multi-copy regions
  (the chr19 LRC/KIR, the MHC, the chrY TSPY array), plausibly because more near-equal copies compete
  than the five alignments mappy reports (best_n 20 not run on p14).
- Reads simulated from the patch sequence (`@patch` loci) map patch coordinates by offset from the
  primary region. This is approximate (patch orientation and indels are ignored), so use those
  values for direction only.

### General or patch-specific? (`code/run_p14_patches.sh`, manuscript Figure 7)

```bash
bash code/run_p14_patches.sh      # after run_p14.sh; about 25 min on 8 cores
```

Every ALT contig, fix patch and novel patch is aligned to its primary region (`code/patch_divergence.py`:
minimap2 asm20 through mappy, in 50-kb chunks) and cut into 10-kb windows of local divergence
(mismatches + indel events per kb). Each window is sampled with 20 molecules from the **primary
haplotype** and 20 from the **contig haplotype**. Capture is emulated against the primary assembly plus
the contig's own class; the target BED is the primary regions of all contigs (17,255 windows, 507
contigs). `code/fig7_patches.py` draws the figure and writes `results/fig7_patches_windows.tsv`,
`results/fig7_patches_contigs.tsv` and `results/fig7_patches_numbers.txt`.

The answer is **both**:

| differences per kb | windows | primary haplotype | contig haplotype | readfish, contig haplotype |
|---|---|---|---|---|
| 0 | 8,204 | 0.46 | 0.46 | 0.97 |
| 1–2 | 2,112 | 0.53 | 0.23 | 0.90 |
| 2–5 | 2,314 | 0.59 | 0.16 | 0.85 |
| > 20 | 254 | 0.59 | 0.03 | 0.23 |

- **General part.** Where the contig copies the primary sequence (48 % of windows, 63 % of fix-patch
  windows), the primary hit falls on either copy, and about half of the reads are kept whichever
  haplotype they come from.
- **Sequence-dependent part.** Where the sequences differ, reads from the contig haplotype go to the
  contig and are ejected (Spearman ρ = −0.69 against divergence). For a fix patch, the contig haplotype
  is the corrected sequence. Reads from the primary haplotype are kept more often (0.59 at 2–5 /kb), but
  not always.
- Per-contig medians (primary / contig haplotype): ALT 0.52 / 0.38, fix 0.51 / 0.48, novel 0.53 / 0.43.
- **Panel genes, contig haplotype:** *CFH* 0.33, *CFHR2* 0.40, *CFHR4* 0.34, *CFHR5* 0.44, *F13B* 0.44,
  *ADAMTS13* 0.51.
- **readfish does not rescue divergent contig haplotypes** (0.23 above 20 /kb): they have no on-target
  secondary alignment to fall back on.
- Against the primary assembly alone, contig-haplotype reads are kept at 0.95–0.99, or 0.83 for the most
  divergent fix windows. This is the control.
- Gene values in Figure 7c average 10-kb windows and differ slightly from the gene ± 2 kb values of
  `p14_gene_keep.tsv`.
- One patch (chr22_ML143378v1_fix) crashed mappy with 50-kb chunks and was re-aligned with 10-kb chunks.
  Five contigs yielded no window of at least 2 kb.

## Would a projected BED fix it? (`code/run_projected_bed.sh`)

```bash
bash code/run_projected_bed.sh     # after run_p14.sh and run_p14_patches.sh
```

A capture BED in primary coordinates says nothing about the ALT and patch contigs. A read whose primary
alignment lands on a contig copy of a target is therefore off target. The alternative to removing the
contigs is to keep them and add their coordinates to the BED. `code/project_bed.py` lifts a BED onto
every contig through the 10-kb alignment windows of Figure 7 (linear interpolation inside each window,
pieces merged with 1-kb tolerance). `as_emulate.py --extra-bed TAG=BED` decides each read against
several BEDs on the same alignments. `results/CKD_SU_V6_projected.bed` is the study panel projected
this way (1,230 intervals).

The +ALT BED (`data/CKD_SU_V6_plus_alt.bed`, the ALT intervals of an HLA-aware panel) carries 18 ALT
intervals, a superset of the two 33- and 35-kb blocks of the clinical BEDs. They sit on 2 of the 7 MHC
haplotypes (GL000251, GL000254), cover the HLA class I and II genes, and leave out CFB/C2/C4 and every
fix or novel patch.

**Panel genes** (163 CKD panel genes with a counterpart contig, 50 molecules per haplotype, hg38.p14,
primary-hit rule; keep-rate primary / contig haplotype):

| gene | standard BED | +ALT HLA BED | projected, ALT only | projected, all contigs |
|---|---|---|---|---|
| *CFB* | 0.32 / 0.13 | 0.32 / 0.13 | 0.92 / 0.91 | 0.92 / 0.91 |
| *C2* | 0.22 / 0.09 | 0.22 / 0.09 | 1.00 / 0.99 | 1.00 / 0.99 |
| *HLA-DRB1* | 1.00 / 0.00 | 1.00 / 0.08 | 1.00 / 0.85 | 1.00 / 0.85 |
| *ADAMTS13* (fix) | 0.40 / 0.44 | 0.40 / 0.44 | 0.40 / 0.44 | 1.00 / 1.00 |
| *CFH* (novel) | 0.68 / 0.28 | 0.68 / 0.28 | 0.68 / 0.28 | 1.00 / 1.00 |

**Genome-wide windows** (the 17,255 windows of Figure 7, each contig with primary + its own class,
primary-hit rule, primary / contig haplotype):

| diff/kb | standard BED | projected BED |
|---|---|---|
| 0 | 0.46 / 0.46 | 0.99 / 0.99 |
| 1–5 | 0.56 / 0.20 | 0.98 / 0.98 |
| >20 | 0.59 / 0.03 | 0.98 / 0.92 |

Overall under hg38.p14: 0.40 → 0.97 (primary-hit), 0.92 → 1.00 (readfish), 0.06 → 0.13 (MAPQ ≥ 1).

- **The loss is a coordinate mismatch between BED and reference.** A complete projection removes it under
  the primary-hit and readfish rules, divergent contig haplotypes included.
- **The projection must be complete.** The +ALT BED, with ALT intervals on HLA genes only, changes
  nothing for CFB/C2. An ALT-only projection leaves fix and novel genes (*ADAMTS13*, *CFH*) lost.
- **It does not help under a MAPQ gate.** Identical copies give MAPQ 0 whatever the BED says.
- *CFB* stays at 0.92 because the projection has small holes where the contig alignment yielded no
  10-kb window. *F13B* is low under every reference because of panel BED coverage, not the contigs.
- For the most divergent HLA haplotypes the projected BED does slightly better than a primary-only
  reference (*HLA-DRB1* contig haplotype 0.85 against 0.63): reads that map nowhere well on the primary
  sequence find their own contig.
- Simulation only, untested on a real run, and MinKNOW's decision rule is not public. Removing ALT and
  patch contigs works whatever the rule; the projected BED works only if the instrument decides on the
  primary alignment without a MAPQ filter.

Full values: `results/projbed_numbers.txt`, `projbed_genes.tsv`, `projbed_divergence.tsv`.

## Clinical reach (`code/clinical_genes.py`)

```bash
python3 code/clinical_genes.py --gencc gencc_submissions.tsv --sf acmg_sf_v3.3.txt
```

The GenCC submissions export (https://search.thegencc.org/download/action/submissions-export-tsv,
downloaded 2026-12-11) and the ACMG SF v3.3 gene list (Lee et al., Genet Med 2025,
doi:10.1016/j.gim.2025.101454) are not distributed here. A gene counts as a disease gene when at least one
GenCC submitter classifies it Definitive, Strong or Moderate. Keep-rates are those of
`results/p14_gene_keep.tsv` (primary-hit rule, gene ± 2 kb).

| capture reference | genes with keep < 0.55 | of which disease genes | of which ACMG SF | disease genes with keep < 0.8 |
|---|---|---|---|---|
| primary + 261 ALT | 485 | 73 | 1 (*MYH11*) | 130 |
| primary + fix patches | 511 | 94 | 4 (*APOB*, *COL3A1*, *GAA*, *PTEN*) | 140 |
| primary + novel patches | 133 | 22 | 0 | 36 |
| hg38.p14 | 1,101 | 201 | 4 (*APOB*, *COL3A1*, *GAA*, *PTEN*) | 288 |

The rows are separate counts, not subsets of one another. An identical copy leaves a keep-rate close to 0.5, so the
threshold is 0.55 and not 0.5 (1,000 molecules per gene; see above). Against the primary assembly alone, no disease
gene is below 0.8.

- 325 of the 1,673 genes with a counterpart contig are established disease genes, and 7 are on the ACMG SF
  list.
- Under hg38.p14 the six actionable genes that lose reads are *APOB* 0.47, *COL3A1* 0.49, *GAA* 0.51 and
  *PTEN* 0.51 (fix patches), *MYH11* 0.55 (ALT) and *SDHB* 0.68 (fix); *KCNQ1* keeps 0.92.
- Disease genes below 0.55 include *CYP21A2*, *TNXB*, *TAP1*/*TAP2*, *PSMB8*/*PSMB9*, *SMN2*, *HRAS*, *SMARCB1*,
  *ZAP70*, *ORAI1*, *SURF1* and *ALMS1*.
- Under the readfish rule, 9 of the 201 stay below 0.8.
- A gene value averages the gene ± 2 kb; a patch may cover only part of a gene.

Full list: `results/clinical_genes_genes.tsv`; numbers: `results/clinical_genes_numbers.txt`.

## Aligner preset of the decision (`code/run_p14_sr.sh`, Additional file 10)

The adaptive-sampling guide of Oxford Nanopore states that the decision aligner uses the short-read preset of minimap2
with modified parameters, which it does not give. The hg38.p14 emulation above uses `map-ont` on 400 bases; it was
repeated with the standard `sr` preset on 400 and 450 bases (same molecules, references and rules).
`results/emu_p14_sr_summary.tsv` holds the run, `results/p14_sr_gene_keep.tsv` the keep-rate per gene and
`results/p14_sr_numbers.txt` the counts:

| | map-ont, 400 b | sr, 400 b | sr, 450 b |
|---|---|---|---|
| genes below 0.8 (of 1,673) | 1,511 | 1,514 | 1,501 |
| disease genes below 0.8 (of 325) | 288 | 289 | 286 |
| genes below 0.55 | 1,101 | 1,105 | 1,084 |
| disease genes below 0.55 | 201 | 200 | 193 |

Gene by gene, sr on 450 bases against map-ont on 400 bases: r = 0.993, median absolute difference 0.015, largest 0.085;
16 genes change side of 0.8. The run takes about 4 h and more than 30 GB of memory.

## Real read starts against the instrument's records (`cohort/read_starts/`, Additional file 11)

For the reads at CFB, C4A-C4B and CD46 that have a MinKNOW record (rejected or read to the end), the first 450 bases
in the order of sequencing were aligned with minimap2 2.31 to hs38DH and to the GRCh38 no-ALT analysis set (`sr` and
`map-ont`). `results/read_starts_crosstab.tsv` gives the counts by capture-reference group, locus, placement of the read
start, mapping quality and record (39,631 reads with a record, 53 libraries; counts only). Against hs38DH with `sr`,
85 % of the CFB read starts have their best alignment on an ALT contig in both groups, and 71 % of the reads were
rejected when the capture reference held the ALT contigs against 0.6 % when it did not. Nearly all these alignments
have a mapping quality of 0, so the agreement holds for a locus and not read by read. The sequence data are not public.

## Whole long reads, outside adaptive sampling (`code/run_fulllen.sh`)

Reads of 6 and 15 kb simulated from the 1,673 genes (primary haplotype, 1 % error, 50 per gene), aligned with minimap2
2.30 map-ont. A read is usable when its primary alignment is on a target gene with MAPQ >= 1.

| reference | 6 kb | 15 kb |
|---|---|---|
| primary only | 99.6 % | 99.9 % |
| + 261 ALT | 78 % | 83 % |
| hg38.p14 | 44 % | 52 % |
| hg38.p14, minimap2 `--alt` (20 reads per gene) | 99.7 % | not run |

Length helps where the copies differ, not where they are identical: *ADAMTS13*, *GAA* and *ZAP70* have no usable read
against hg38.p14 at either length. `--alt` takes the list of non-primary contigs and is off by default. Per gene:
`results/fulllen_genes.tsv`.

The threshold matters (`code/fulllen_mapq.py`, `results/fulllen_mapq_genes.tsv`, 6-kb reads): against hg38.p14 the
usable fraction is 43.6 % at MAPQ >= 1, 38.0 % at MAPQ >= 5 and 27.0 % at MAPQ >= 20; with `--alt` it is 99.7 %, 99.1 %
and 97.9 %, as against the primary assembly alone.

## Real reads re-aligned to hg38.p14 (`cohort/realign_p14/`, Figure 8)

Reads of 43 clinical libraries captured against an alt-free reference, at the panel genes that have a counterpart
contig, re-aligned with minimap2 2.31 map-ont to the primary assembly of hg38.p14, to the full hg38.p14, and to the
full hg38.p14 with `--alt`. Depth with samtools bedcov, SNVs with bcftools (MAPQ >= 20, QUAL >= 30, depth >= 10, no
indel). The sequence data are not public; `results/realreads_p14_genes.tsv` gives the result per gene, aggregated over
the libraries (147 genes with a depth of 8 or more on the primary assembly in at least three libraries), and
`results/realreads_p14_summary.txt` the totals. `results/realreads_p14_snv_profile.txt` compares the SNVs lost with the SNVs kept
(transition/transversion ratio, frequency across libraries; `cohort/realign_p14/m5_snv_sites.py` and `m5_snv_profile.py`;
the list of sites is not distributed). `results/table3_ten_genes.tsv` (`code/table3_genes.py`) is Table 3 of the manuscript.

| | hg38.p14, default | hg38.p14, `--alt` |
|---|---|---|
| reads whose primary alignment is on an ALT or patch contig (median of libraries) | 40.1 % | 2.5 % |
| genes outside HLA (133) below half of their depth on the primary assembly (MAPQ >= 20) | 119 | 0 |
| SNVs of these genes that are no longer called | 66.9 % | 2.8 % |
| HLA genes (14) below 80 % of their depth | 14 | 11 |
| SNVs of the HLA genes that are no longer called | 94.2 % | 79.1 % |

At *C2* and *CFB* every SNV is lost by default and none with `--alt`. `--alt` does not restore the HLA genes: reads
from divergent HLA haplotypes still align better to the MHC ALT haplotypes. Real reads lose more than the simulated
ones (median relative depth 0.04 at MAPQ >= 1, against 0.47 usable in simulation).

```bash
export WORKDIR=<folder with the scripts> MANIFEST=<cohort manifest> REF=<GRCh38 no-ALT analysis set FASTA>
sbatch m5_prep.sbatch      # hg38.p14 (put hg38.p14.fa.gz in WORKDIR), primary assembly, minimap2 indexes, task list
sbatch m5_array.sbatch     # one task per library
python3 m5_summarise.py    # per-gene table and totals
```

## Allele balance at heterozygous sites (`cohort/allele_balance/`)

Does the capture lose one allele more than the other? Allele counts (bcftools mpileup, MAPQ >= 20, base quality >= 10)
at heterozygous sites of the *C2*-*CFB* block, the HLA class I and class II genes and 20 control intervals of the
panel, in 108 libraries captured against an ALT-bearing reference and 43 against an alt-free one. Sites are chosen in
the alt-free libraries only (heterozygous in at least two other libraries). The counts of the alt-free libraries are
thinned to the depths of the ALT-bearing ones (exact hypergeometric expectation) before the comparison; intervals
from 1,000 resamplings of the libraries. `results/allele_balance_summary.txt`; restricted to the 21 alt-free
libraries of the analysed cohort: `results/allele_balance_summary_cohort_only.txt`.

| regions | sites | apparent heterozygotes, ratio | minor-allele fraction, ratio | reference-allele reads, ratio |
|---|---|---|---|---|
| control intervals | 10,266 | 0.99 (0.95-1.04) | 1.00 (1.00-1.00) | 1.00 (1.00-1.00) |
| *C2*-*CFB* | 191 | 0.91 (0.73-1.15) | 0.99 (0.98-1.00) | 1.02 (0.99-1.04) |
| HLA class I | 1,660 | 0.68 (0.58-0.81) | 0.92 (0.90-0.94) | 1.14 (1.09-1.18) |
| HLA class II | 7,263 | 0.47 (0.38-0.57) | 0.93 (0.91-0.95) | 1.08 (1.05-1.12) |

No imbalance is detected at *C2*-*CFB*. At the HLA genes the remaining reads favour the reference allele. The two
groups are different persons, and the analysis does not tell ejection from poorer alignment of short remnants.

```bash
export WORKDIR=<folder with the scripts> MANIFEST=<cohort manifest> REF=<GRCh38 no-ALT analysis set FASTA>
sbatch m4.sbatch           # counts, site list, counts at the sites, statistics (m4_summary.txt)
```

## Short paired reads, minimap2 and bwa-mem (`code/run_shortread.sh`)

Pairs of 2 x 150 and 2 x 100 b (insert 400 +/- 50 b, 0.2 % substitutions, 100 fragments per gene) simulated from the same
genes. Usable as above (primary alignment on the gene, MAPQ >= 1). bwa-mem 0.7.19; its ALT-aware mode reads `INDEX.alt`.

| reference and aligner | 2 x 150 | 2 x 100 | disease genes < 80 % (of 325, 2 x 150) |
|---|---|---|---|
| primary only, minimap2 sr or bwa-mem | 93.1 % | 91.8 % (minimap2) | 5 |
| + 261 ALT, minimap2 sr | 56.7 % | 54.7 % | 143 |
| hg38.p14, minimap2 sr, with or without `--alt` | 16 % | 14 % | 306 |
| hg38.p14, bwa-mem, .alt ignored (`-j`) | 15.9 % | 13.8 % | 306 |
| hg38.p14, bwa-mem ALT-aware, all ALT contigs and patches listed | 93.1 % | 91.9 % | 5 |
| hg38.p14, bwa-mem ALT-aware, only the 261 GRCh38 ALT contigs listed | 47.4 % | 45.9 % | 185 |
| + 261 ALT, no patch, bwa-mem without .alt file | 56.7 % | 54.7 % | 143 |
| + 261 ALT, no patch, bwa-mem with the 261 ALT contigs listed (common setting) | 93.1 % | 91.8 % | 5 |

Short reads lose more than long reads; what protects them is bwa-mem's ALT-aware mode, not their length. The .alt list
distributed for GRCh38 (bwakit hs38DH) has no patch, so the patches are not covered. In the common setting, an ALT
reference without patch and its standard list, bwa-mem loses nothing: no gene differs by more than 0.1 from the
primary assembly alone. minimap2 `--alt` has no effect in
the sr preset. History of `--alt` (minimap2 git): added 20 Jan 2020 (commit eb3ed69), first released in 2.18 (9 Apr 2021),
not in the release notes or the README, one line in the man page, off by default, not exposed by mappy (used by readfish).
Per gene: `results/shortread_genes.tsv`.

## Caveats on the legacy T2T / CFHR3-CFHR1 demonstration (V13 Fig. 5)

The legacy run reports 0 % of CFHR3-CFHR1 reads at their "true locus" on a CFHR3-CFHR1-masked
reference. This is a **placement** metric, and it is 0 by construction because the locus does not
exist in that reference. The capture keep-rate is 0.91 against 0.99. The reads land on CFH, CFHR2 and
CFHR4, which are in the BED, so they are kept, sequenced in full and placed correctly once
re-aligned on GRCh38. A missing segment therefore costs little at capture when its paralogues are
targeted. Its cost is at alignment (Hamza et al. 2023), and that cost is reversible.

The T2T + patch driver targets every contig of the capture reference in full, so its keep-rate is
not informative. Its "~14 % ejected at MAPQ 0" depends on a MAPQ gate that readfish does not apply,
and that the C4 data argue MinKNOW does not apply either. The reference used is masked GRCh38, not
CHM13. To test a real T2T capture reference, use `as_emulate.py --ref chm13=… --ref-bed chm13=<BED
in CHM13 coordinates>` and read `keep_rate`, not `placement_ok`.

## Citation

Please cite the article and the archived version of this repository (`CITATION.cff`).

- Hamza A, et al. Eur J Hum Genet. 2023;31:730-732. doi:10.1038/s41431-023-01350-8.
- Payne A, et al. Readfish. Nat Biotechnol. 2021;39:442-450. Li H. Minimap2. Bioinformatics 2018.

Functional Nephrogenomics, Sorbonne Université / AP-HP.
