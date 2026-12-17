# Pipeline results and metadata audit, PRJEB91658

16 December 2026. Reads and run records from ENA.

## What was done

| Step | Real study reads | Notes |
|---|---|---|
| FastQC, fastp, MultiQC | **Done for 25 runs** | Proposed set A |
| metaSPAdes | Done for 1 run | ERR15198536, from a random 2 million of its 8.42 million filtered read pairs, without read error correction |
| MAG recovery (MetaBAT2) | Done for 1 run | 12 bins, 6 of them genome-sized |
| Prokka | Done for 1 run | All 12 bins |
| DefenseFinder | Done for 1 run | 66 systems in 7 bins |
| R analysis and figures | **Done for 25 runs** | Composition, diversity and batch comparison. Genome figures cover 1 run |
| Kraken2 | **Done for 25 runs** | With a gut database built for this project, not Standard-8 |
| CheckM2 | **Not run, reported as not feasible** | Its reference database could not be accessed. Genome quality is unknown |
| GTDB-Tk | **Not run** | Too large for this computer. Its first step, comparing genomes with GTDB representatives, was repeated with skani for the genome-sized bins. Five of six have a GTDB name |

The group plan gives each of the four students 25 runs. The 25 runs here are **proposed set A**, because the assigned list in the master spreadsheet was not available. Check them against that list before you submit. If another student has the same runs, the group's results would count them twice.

The genome steps were done on one run, ERR15198536, as a worked example. The plan asks for them only "where suitable and feasible".

## Results

### Read quality, 25 runs

| Measure | Median | Lowest | Highest |
|---|---|---|---|
| Read pairs (millions) | 8.9 | 7.3 | 12.4 |
| Kept after filtering (%) | 99.5 | 98.2 | 99.7 |
| Bases at Q30 or better after filtering (%) | 94.7 | 92.5 | 98.1 |
| GC (%) | 47.3 | 42.9 | 54.1 |
| Duplicates (%) | 18.0 | 9.0 | 22.5 |

Together the runs hold 235.6 million read pairs, of which 234.2 million were kept. Every download passed its MD5 check and every read total matches ENA.

All 50 raw FASTQ files pass FastQC for base quality, adapters, duplication and N content. Fourteen files have a warning for base content, and 13 files, all from batch FKDN24, have one for overrepresented sequences. Two checks failed in some files:

- **Per-tile quality** fails in 23 of the 24 files from batch FKDN24 and in none of the 26 from ZKDN23. This means some areas of the flow cell gave lower quality than others. Overall quality in FKDN24 is still high (about 97% of bases at Q30 or better, against 93% in ZKDN23), so the runs were kept.
- **GC content** fails in three runs (ERR15199127, ERR15199659, ERR15199885). FastQC expects one genome, so this is common in mixed samples. In two of the three the largest genus is *Bifidobacterium*, which has high GC.

### Genus composition (Kraken2), 25 runs

| Measure | Median | Lowest | Highest |
|---|---|---|---|
| Read pairs classified (%) | 63.8 | 33.7 | 80.5 |
| Genera above 0.1% | 45 | 31 | 57 |
| Shannon diversity, genus level | 2.99 | 2.33 | 3.40 |

The 12 genera with the highest median, as a share of read pairs assigned to a genus (%):

| Genus | Median | Lowest | Highest | Runs above 1% |
|---|---|---|---|---|
| *Bacteroides* | 12.8 | 2.2 | 28.5 | 25 |
| *Blautia* | 8.0 | 1.9 | 19.2 | 25 |
| *Phocaeicola* | 7.4 | 0.7 | 19.1 | 24 |
| *Bifidobacterium* | 5.9 | 0.0 | 47.3 | 18 |
| *Faecalibacterium* | 5.8 | 0.8 | 19.9 | 22 |
| *Agathobacter* | 4.3 | 0.1 | 18.2 | 20 |
| *Collinsella* | 3.7 | 0.0 | 9.5 | 19 |
| *Alistipes* | 2.8 | 0.5 | 11.4 | 22 |
| *Dorea* | 2.1 | 0.2 | 6.4 | 19 |
| *Ruminococcus* | 1.7 | 0.1 | 14.6 | 14 |
| *Parabacteroides* | 1.6 | 0.3 | 5.9 | 17 |
| *Mediterraneibacter* | 1.5 | 0.5 | 7.4 | 19 |

![Genus composition](R2_genus_composition.png)

Figure 1. Genus composition of the 25 runs. Unclassified reads are left out.

- **Common gut bacteria dominate.** *Bacteroides*, the genus with the highest median, is above 1% in every run.
- **People differ a lot.** *Bifidobacterium* makes up 47% of one run (ERR15199127) and 36% of another (ERR15199885), but almost nothing in others. *Escherichia* makes up 38% of ERR15199468.
- **Genera linked to colorectal cancer are rare here.** *Fusobacterium* is above 0.1% in one run only (1.4% in ERR15198713). *Parvimonas* is above 0.1% in one other run (0.5% in ERR15199127). *Peptostreptococcus* and *Porphyromonas* never reach 0.1%. There are no diagnoses, so none of this can be read as a sign of cancer. ERR15198713 also has the most human DNA of the 25 runs, so it is the one to look at first if diagnoses ever become available. One important species, *Peptostreptococcus stomatis*, is not in the database and would be missed.
- **Many reads stay unclassified.** The share ranges from 20% to 66%. The gut database lacks species that have no complete genome in ENA. Human DNA does not explain it (see the label check below). A low classified share means the composition of that run is less certain, above all for ERR15200240 (34% classified). In ERR15199885, 21% of reads go to *Parafannyhessea*. That may really be a related species that the database lacks, so do not draw conclusions from it.

### Do the two library batches differ?

Thirteen runs come from batch ZKDN23 and twelve from FKDN24.

| Measure | FKDN24, median | ZKDN23, median | p |
|---|---|---|---|
| Read pairs (millions) | 9.0 | 8.9 | 0.68 |
| Duplicates (%) | 17.8 | 18.0 | 0.76 |
| Read pairs classified (%) | 64.1 | 63.8 | 0.81 |
| Shannon diversity | 3.07 | 2.92 | 0.85 |

Batch explains 3.1% of the variation in genus composition (PERMANOVA, p = 0.73). No batch difference was detected, so the two batches can be analysed together here. With 25 runs, only a large effect would have been found.

![Runs by genus composition](R5_ordination.png)

Figure 2. Each point is a run. Points close together have similar genus composition. The two batches overlap.

![Classified reads and diversity by batch](R6_batches.png)

Figure 3. Share of reads classified and diversity in each batch. Lines are medians.

### All 25 runs

| Run | Batch | Read pairs (millions) | Kept (%) | Q30 (%) | GC (%) | Duplicates (%) | Classified (%) | Shannon | Largest genus (%) |
|---|---|---|---|---|---|---|---|---|---|
| ERR15198536 | ZKDN23 | 8.46 | 99.6 | 93.8 | 48.2 | 21.1 | 66.3 | 2.47 | *Bacteroides* (23) |
| ERR15198688 | ZKDN23 | 10.61 | 99.5 | 93.7 | 46.3 | 17.7 | 77.6 | 2.94 | *Ruminococcus* (15) |
| ERR15198713 | ZKDN23 | 8.95 | 99.6 | 92.7 | 45.3 | 19.2 | 73.5 | 2.81 | *Bacteroides* (19) |
| ERR15198728 | FKDN24 | 10.87 | 99.1 | 98.1 | 46.5 | 20.4 | 55.2 | 3.18 | *Faecalibacterium* (13) |
| ERR15198895 | ZKDN23 | 9.97 | 99.4 | 92.5 | 47.3 | 16.8 | 57.7 | 3.20 | *Segatella* (13) |
| ERR15198983 | FKDN24 | 9.04 | 99.4 | 97.3 | 45.1 | 10.9 | 80.2 | 2.48 | *Bacteroides* (29) |
| ERR15199050 | ZKDN23 | 11.94 | 99.5 | 93.0 | 49.2 | 17.8 | 45.6 | 3.25 | *Ruminococcus* (14) |
| ERR15199127 | FKDN24 | 7.31 | 99.3 | 97.9 | 49.6 | 15.2 | 68.4 | 2.33 | *Bifidobacterium* (47) |
| ERR15199207 | ZKDN23 | 7.44 | 99.6 | 93.0 | 49.0 | 14.9 | 52.7 | 3.40 | *Akkermansia* (17) |
| ERR15199257 | ZKDN23 | 10.73 | 99.5 | 92.9 | 46.7 | 14.9 | 61.6 | 3.14 | *Bacteroides* (20) |
| ERR15199272 | ZKDN23 | 8.33 | 99.6 | 93.3 | 46.1 | 18.0 | 67.0 | 2.77 | *Agathobacter* (18) |
| ERR15199324 | FKDN24 | 8.55 | 99.4 | 97.1 | 47.7 | 9.0 | 70.7 | 3.11 | *Bacteroides* (13) |
| ERR15199359 | ZKDN23 | 12.36 | 99.4 | 93.4 | 48.7 | 18.2 | 49.6 | 3.25 | *Bifidobacterium* (15) |
| ERR15199459 | ZKDN23 | 8.91 | 99.6 | 93.0 | 48.1 | 17.1 | 62.7 | 2.92 | *Blautia* (19) |
| ERR15199468 | ZKDN23 | 8.68 | 99.7 | 94.0 | 46.4 | 19.7 | 63.8 | 2.79 | *Escherichia* (38) |
| ERR15199628 | ZKDN23 | 10.63 | 99.6 | 94.7 | 46.6 | 20.1 | 80.3 | 2.90 | *Phocaeicola* (19) |
| ERR15199659 | FKDN24 | 7.45 | 99.1 | 97.9 | 48.8 | 17.3 | 55.5 | 3.21 | *Streptococcus* (17) |
| ERR15199689 | ZKDN23 | 8.05 | 99.7 | 94.1 | 46.6 | 20.9 | 80.5 | 2.70 | *Bacteroides* (25) |
| ERR15199799 | FKDN24 | 8.90 | 99.5 | 97.7 | 48.2 | 22.5 | 69.6 | 2.99 | *Faecalibacterium* (20) |
| ERR15199885 | FKDN24 | 11.43 | 99.2 | 96.8 | 54.1 | 18.9 | 57.9 | 2.48 | *Bifidobacterium* (36) |
| ERR15199890 | FKDN24 | 9.49 | 99.5 | 97.6 | 46.9 | 21.5 | 72.9 | 3.08 | *Escherichia* (16) |
| ERR15199898 | FKDN24 | 7.66 | 99.1 | 97.1 | 49.2 | 9.8 | 53.3 | 3.29 | *Bifidobacterium* (19) |
| ERR15199899 | FKDN24 | 7.49 | 99.1 | 97.1 | 49.3 | 10.0 | 67.9 | 3.15 | *Bacteroides* (16) |
| ERR15200112 | FKDN24 | 10.94 | 99.3 | 97.3 | 46.4 | 21.6 | 60.3 | 3.06 | *Blautia* (17) |
| ERR15200240 | FKDN24 | 11.46 | 98.2 | 98.1 | 42.9 | 18.4 | 33.7 | 2.94 | *Agathobacter* (18) |

### Recovered genomes, ERR15198536

The assembly has 196,915 contigs and 108.2 million bases, with an N50 of 646 bases. 71.0% of all filtered reads map back to it. The assembly is very fragmented, probably in part because only about a quarter of the reads were assembled. MetaBAT2 placed 22.1% of the assembled bases into 12 bins. These six are over 1 million bases:

| Bin | Size (million bases) | Contigs | N50 (thousand bases) | Most likely species | Identity to reference (%) | Share of bin aligned (%) | Bases from main species (%) | Defence systems |
|---|---|---|---|---|---|---|---|---|
| bin 6 | 5.43 | 1,091 | 6.3 | Mixture of several *Faecalibacterium* species | 95.3 | 33 | 34 | 7 |
| bin 4 | 4.48 | 1,269 | 3.9 | *Phocaeicola vulgatus*, mixed with *P. massiliensis* | 99.1 | 64 | 65 | 22 |
| bin 11 | 3.85 | 116 | 68.4 | *Bacteroides eggerthii* | 99.0 | 84 | 91 | 11 |
| bin 1 | 3.10 | 141 | 39.9 | *Alistipes onderdonkii* | 99.1 | 92 | 98 | 8 |
| bin 8 | 2.92 | 95 | 45.5 | *Agathobacter rectalis* | 97.7 | 79 | 98 | 12 |
| bin 10 | 2.06 | 167 | 18.6 | *Ruminococcoides intestinale* (see the GTDB names below) | 97.8 | 81 | 97.8, by skani | 5 |

"Identity" and "aligned" come from skani. "Bases from main species" comes from classifying the bin's own contigs with Kraken2, except for bin 10, whose species is not in the Kraken2 database. Its figures come from the GTDB comparison below.

![Recovered genomes](R3_genomes.png)

Figure 4. Size and N50 of the 12 bins. Bins over 1 million bases are labelled. "Mixed" means a second species makes up at least 10% of the bases.

- **Bins 1, 8, 10 and 11 are the ones to rely on.** Each matches one species, and over 90% of its bases come from that species.
- **Bin 6 is not one genome.** It holds at least three *Faecalibacterium* species, none above about a third of its bases. Do not report it as a MAG.
- **Bin 4 is mostly *Phocaeicola vulgatus*** with some *P. massiliensis*. Its 22 defence systems may come from more than one organism.
- **Bin 10 was unidentified at first** because its species has no complete genome in ENA. It is now matched to *Ruminococcoides intestinale*. NCBI still labels many genomes of this species *Ruminococcus bromii*.

The other six bins are 0.2 to 0.5 million bases and are probably fragments of genomes. CheckM2 was not run because its reference database could not be accessed, so genome completeness and contamination are unknown. The four clean bins are therefore reported as "draft genomes", without a quality class.

### GTDB names, without GTDB-Tk

GTDB-Tk starts by comparing each genome with GTDB's representative genome for every species, using skani. A genome gets the species name if it is close enough (usually at least 95% identity) and at least half of it aligns. The same comparison was made here for the representatives of the species these bins matched, and for bin 10 also against more than 80 other species of its genus. That is not every species in the genus.

| Bin | GTDB classification (release 232) | Representative | Identity (%) | Share of bin aligned (%) | Share of representative aligned (%) | Use it? |
|---|---|---|---|---|---|---|
| bin 1 | Bacteroidota; Bacteroidia; Bacteroidales; Rikenellaceae; *Alistipes*; ***Alistipes onderdonkii*** | GCA_025145285.1 | 97.6 | 87 | 70 | Yes |
| bin 8 | Bacillota; Clostridia; Lachnospirales; Lachnospiraceae; *Roseburia*; ***Roseburia rectalis*** | GCA_000020605.1 | 98.2 | 81 | 69 | Yes |
| bin 10 | Bacillota; Clostridia; Oscillospirales; Acutalibacteraceae; *Ruminococcoides*; ***Ruminococcoides intestinale*** | GCA_040096305.1 | 97.8 | 81 | 72 | Yes |
| bin 11 | Bacteroidota; Bacteroidia; Bacteroidales; Bacteroidaceae; *Bacteroides*; ***Bacteroides eggerthii*** | GCA_025146565.1 | 99.1 | 83 | 76 | Yes |
| bin 4 | Bacteroidota; Bacteroidia; Bacteroidales; Bacteroidaceae; *Phocaeicola*; ***Phocaeicola vulgatus*** | GCA_964248265.1 | 99.0 | 64 | 54 | With care: mixed bin |
| bin 6 | Bacillota; Clostridia; Oscillospirales; Ruminococcaceae; *Faecalibacterium*; no species | none | | | | No: a mixture |

- ***Roseburia rectalis* and *Agathobacter rectalis* are the same organism.** GTDB uses the first name and NCBI the second. The Kraken2 tables use the NCBI name. Use one throughout and mention the other once.
- **Bin 10:** its identity to the next closest species tested, *Ruminococcoides bromii*, is 95.1%. GTDB's other two close names (*R. intestinale*_A and *R. bromii*_A) and 78 further species of the genus did not match. Older GTDB releases (207 to 220) call the matched species *Ruminococcus_E bromii_B*.
- **The small bins** (2, 3, 5, 7, 9 and 12) are fragments and were not given GTDB names.

**How to describe this in your report:** "GTDB-Tk was not run because its reference data were too large for the available computer. Instead, genome-sized bins were assigned GTDB species (release 232) by average nucleotide identity to GTDB representative genomes with skani 0.4.0, requiring at least 95% identity over at least 50% of the bin." Do not write that GTDB-Tk was used.

### Defence systems, ERR15198536

DefenseFinder found 66 systems of 38 types in 7 of the 12 bins. Restriction-modification systems are the largest group (16 across types I, II, IIG and III). CRISPR-Cas systems were found in bin 6 (three) and bin 11 (one). Bins 2, 3, 7, 9 and 12 had none, but they are small fragments, so that does not show the organisms lack defences.

![Defence systems per genome](R4_defense_systems.png)

Figure 5. Number of defence systems of each type in each bin. Blank cells are zero.

### Is the "tissue" label real?

ENA labels 24 of these 25 runs as tissue and one as feces. A tissue biopsy should be mostly human DNA. The share of human DNA was estimated from a short piece of the human Alu repeat in about 0.6 million reads of each run.

- The 24 "tissue" runs hold an estimated **0.01% human DNA (median)**. The highest is 3.2%, in ERR15198713. 22 of the 24 are below 0.5%.
- The one "feces" run holds 0.6%, more than most of the "tissue" runs.
- Between 34% and 80% of the read pairs in the "tissue" runs match gut bacteria.

This is what stool looks like, so the label is almost certainly wrong for these runs. One caution: the check would mislead if human reads were removed before upload. The estimates are in `human_dna_check.csv`.

## Metadata audit: what the group needs to know

**1. Do not compare "feces" with "tissue".** ENA labels 117 runs as feces and 1,853 as tissue. The label changes once when runs are sorted by participant code: every code up to CCA1010427 says feces, every code from CCA1010428 says tissue. The study record and the published paper both describe stool samples only. This looks like a form-filling error, not two kinds of sample. All 24 "tissue" runs checked here look like stool (see above).

**2. The sample title is not a diagnosis.** All 1,970 runs are titled "Colorectal cancer microbiome". In the paper, 1,076 of 1,762 participants had no neoplasia and 28 had colorectal cancer only. ENA gives no diagnosis, age, sex or collection date for any run, so cancer and control runs cannot be told apart from public data.

**3. There are two library batches.** Library IDs beginning ZKDN23 (809 runs) and FKDN24 (1,161 runs) were sequenced on different flow cells. If one student's runs come mostly from one batch, differences between students may be batch effects.

![Sample labels and read depth](stage1_audit.png)

Figure 6. **a**, Runs whose participant code starts CCA101, the only group with both labels, in code order. The dashed line marks the single change of label after run 117. **b**, Reads per run for runs with data. Three runs with no reads and six above 60 million are not drawn.

## Checks on all 1,970 runs

| Check | Result |
|---|---|
| Layout and strategy | All paired-end, whole-genome shotgun, metagenomic, 150-base reads |
| No FASTQ files generated by ENA | 3 runs: ERR15198604, ERR15199626, ERR15200135 |
| Participant codes | 1,925, so runs are not all separate people |
| Sequenced twice | 45 participants (90 runs); same library on two flow cells each time |
| Fewer than 10 million reads | 60 runs, including the 3 with none; 56 of the 60 are repeat runs |
| More than 30 million reads | 25 runs; largest 145 million |
| Median reads per run | 19.2 million |
| Total FASTQ size | 2.54 TB |
| Clinical data, collection date | None |
| Instrument | ENA says NovaSeq X Plus for every run; the paper says NovaSeq 6000. Check before writing Methods |

ENA's read totals count single reads, not pairs. All 25 downloaded runs confirm this. The median of 19.2 million reads is therefore 9.6 million pairs.

## Proposed allocation

The assigned list in the master spreadsheet was not available, so this is a proposal, not a record of what was agreed. It leaves out runs with no FASTQ files, repeat sequencing, under 10 million reads or over 30 million. From the remaining 1,851 runs it draws 50 from each library batch at random (seed 91658). No participant appears twice.

| Set | Runs | ZKDN23 | FKDN24 | Median reads (millions) | Download (GB) |
|---|---|---|---|---|---|
| A | 25 | 13 | 12 | 17.9 | 31.8 |
| B | 25 | 13 | 12 | 19.4 | 34.1 |
| C | 25 | 12 | 13 | 19.8 | 33.3 |
| D | 25 | 12 | 13 | 19.3 | 33.1 |

Proposed set A, the 25 runs analysed here:

| Run | Experiment | Sample | Participant code | Batch | Reads (millions) |
|---|---|---|---|---|---|
| ERR15198536 | ERX14604177 | SAMEA118657323 | CCA1010235 | ZKDN23 | 16.9 |
| ERR15198688 | ERX14604329 | SAMEA118657475 | CCA1010482 | ZKDN23 | 21.2 |
| ERR15198713 | ERX14604354 | SAMEA118657500 | CCA1010526 | ZKDN23 | 17.9 |
| ERR15198728 | ERX14604369 | SAMEA118657515 | CCA1010552 | FKDN24 | 21.7 |
| ERR15198895 | ERX14604536 | SAMEA118657682 | CCA1020060 | ZKDN23 | 19.9 |
| ERR15198983 | ERX14604624 | SAMEA118657770 | CCA1020246 | FKDN24 | 18.1 |
| ERR15199050 | ERX14604691 | SAMEA118657837 | CCA1050035 | ZKDN23 | 23.9 |
| ERR15199127 | ERX14604768 | SAMEA118657914 | CCA1050147 | FKDN24 | 14.6 |
| ERR15199207 | ERX14604848 | SAMEA118657994 | CCA1060018 | ZKDN23 | 14.9 |
| ERR15199257 | ERX14604898 | SAMEA118658044 | CCA1070122 | ZKDN23 | 21.5 |
| ERR15199272 | ERX14604913 | SAMEA118658059 | CCA1070150 | ZKDN23 | 16.7 |
| ERR15199324 | ERX14604965 | SAMEA118658111 | CCA1070245 | FKDN24 | 17.1 |
| ERR15199359 | ERX14605000 | SAMEA118658146 | CCA1080041 | ZKDN23 | 24.7 |
| ERR15199459 | ERX14605100 | SAMEA118658246 | CCA1130100 | ZKDN23 | 17.8 |
| ERR15199468 | ERX14605109 | SAMEA118658255 | CCA1130119 | ZKDN23 | 17.4 |
| ERR15199628 | ERX14605269 | SAMEA118658415 | CCA1190056 | ZKDN23 | 21.3 |
| ERR15199659 | ERX14605300 | SAMEA118658446 | CCA1190123 | FKDN24 | 14.9 |
| ERR15199689 | ERX14605330 | SAMEA118658476 | CCA1200023 | ZKDN23 | 16.1 |
| ERR15199799 | ERX14605440 | SAMEA118658586 | CCA1230167 | FKDN24 | 17.8 |
| ERR15199885 | ERX14605526 | SAMEA118658672 | CCA1250124 | FKDN24 | 22.9 |
| ERR15199890 | ERX14605531 | SAMEA118658677 | CCA1250132 | FKDN24 | 19.0 |
| ERR15199898 | ERX14605539 | SAMEA118658685 | CCA1250143 | FKDN24 | 15.3 |
| ERR15199899 | ERX14605540 | SAMEA118658686 | CCA1250145 | FKDN24 | 15.0 |
| ERR15200112 | ERX14605753 | SAMEA118658899 | CCA1260450 | FKDN24 | 21.9 |
| ERR15200240 | ERX14605881 | SAMEA118659027 | CCA1290030 | FKDN24 | 22.9 |

## Methods

Paired FASTQ files were downloaded from ENA and verified by MD5 sum. FastQC 0.13.0 was run on the raw reads. fastp 1.4.0 removed adapters and poly-G tails, read pairs in which more than 40% of a read's bases fell below Q20, and reads shorter than 50 bases. MultiQC 1.35 collected the reports. The same steps and settings were used for all 25 runs.

Genus shares are read pairs assigned to a genus divided by all read pairs assigned to any genus. Shannon diversity was calculated from them. Batches were compared with Wilcoxon rank-sum tests and, for composition, PERMANOVA on Bray-Curtis distances (9,999 permutations). The p values are exploratory and not corrected for multiple tests.

Human DNA was estimated by counting a 25-base piece of the Alu repeat in the first 40 MB of each read 1 file. Human chromosomes 1, 8 and 20 (GRCh38) show that 1.1% of purely human 150-base reads would contain it.

For ERR15198536, 2,000,000 filtered read pairs were drawn at random (seqkit 2.14.0, seed 11) and assembled with metaSPAdes 4.3.0 without its read error correction step. Both choices were made to fit a small computer. All 8,421,991 filtered pairs were mapped to the contigs with Bowtie2 2.5.5, and contigs of at least 1,500 bases were binned with MetaBAT2 2.18. Bins were annotated with Prokka 1.15.6 in metagenome mode and searched with DefenseFinder 3.0.0 (defence models 3.1.0, CasFinder 3.1.0). Tables were made in Python and figures in R with ggplot2.

Reads were classified with Kraken2 2.17.2 (confidence 0.1, at least 3 hit groups) against a gut database built for this project on 16 December 2026, because the Standard-8 index could not be downloaded. The database holds 999 complete genomes from ENA, covering 844 species and 295 genera. Species were included if ENA has a complete genome isolated from the human gut, or if they belong to one of 26 typical gut families and at least one of their genomes is from a human or has no host recorded. Common gut species have up to four strains. Unnamed genomes that duplicate a named species, genomes whose sequence contradicts their label, and second names for one species were removed using whole-genome identity (skani 0.4.0, 95% identity over at least 50% of one of the genomes). The full list is in `metadata/gut_reference_genomes.tsv`.

Bins were compared with the same 999 genomes using skani. A bin gets a species name at 95% identity or more across at least 50% of the bin. Its contigs were also classified with Kraken2, and a bin is called mixed if a second species holds at least 10% of its bases.

For GTDB names, classifications and representative accessions were looked up on the GTDB website (release 232) on 16 December 2026, and the representative genomes were downloaded from NCBI. For bin 10, 36 conserved proteins were first compared with one genome per genus (tblastn) to find its closest relatives. The limits were at least 95% identity over at least 50% of the bin. GTDB-Tk itself uses a limit set for each species and the larger of the two aligned shares.

The filter and Kraken2 thresholds are proposed starting values that the group still has to agree.

## Tests with known answers

- **Reads and Kraken2:** two synthetic samples with 12 known components. Largest error 0.06 percentage points.
- **Gut database:** reads simulated from genomes left out of the database. For 14 unseen strains of species it contains, 89% of read pairs got the right genus and 1% a wrong one. 74% got the right species and 6% a wrong one. Genus results varied by species, from 77% (*Agathobacter rectalis*) to 99% (*Anaerostipes hadrus*). For six species it does not contain, most read pairs stayed unclassified, but 73% of one (*Ruminococcus bovis*) went to the closely related genus *Ruminococcoides*. One test genome was replaced after it proved to be mislabelled in ENA. The test also exposed an error in an earlier version of the database, which was rebuilt.
- **Genomes:** a mock community simulated from real *Escherichia coli*, *Bacteroides fragilis* and *Haemophilus influenzae* genomes. Three bins came back for three genomes. Each held 94% to 97% of its source genome, with every assigned contig from the right species. skani named the two species that are in the reference set and left the third, which is not, unnamed. A simple three-species mix is much easier than a gut sample.
- **DefenseFinder:** on the *E. coli* K-12 bin it found that strain's well-known type I-E CRISPR-Cas, McrBC and type I restriction systems.

## Limits

- The 25 runs are a proposed set, not a confirmed assignment. They do not describe the group's 100 runs or the whole study.
- Genomes were recovered from one run only.
- No genome has a quality estimate. The clean bins cover 69% to 76% of their GTDB representative, which is only a rough hint of completeness, because strains differ.
- GTDB names come from a comparison with chosen representatives, not with all of GTDB, and no genome was placed in the GTDB tree.
- The gut database misses species that have no complete genome in ENA, such as *Ruminococcus bromii*, *Ruminococcoides intestinale* and *Gemmiger formicilis*. Their reads are unclassified or go to a relative. Bin 10 shows the effect: *R. intestinale* makes up about 2.5% of the reads of ERR15198536 but is missing from its Kraken2 table. Use genus results in preference to species results.
- The gut database has no human, viral or fungal sequence. Human DNA was estimated separately and roughly. Viruses and fungi were not measured.
- These Kraken2 results cannot be combined with results from another database. The whole group must use one.
- The genome results come from a quarter of one run's reads. Assembling all of them on a server should recover more and better genomes.
- The CheckM2 and GTDB-Tk commands in the pipeline match the installed versions' options, but neither has been run on data.
- The pipeline ran on Linux. It has not been run on a Mac.

## Running GTDB-Tk itself (optional)

This is only needed if your supervisor insists on GTDB-Tk output. The GTDB names above cover the same question for the genome-sized bins.

KBase is a free public website that runs GTDB-Tk for you. Its app uses GTDB release 214 at the latest, which is older than the current release, so state the release in your methods.

1. Create an account at https://www.kbase.us and start a new Narrative.
2. Unzip `bins_for_GTDB-Tk.zip`. In the Narrative, open the Import tab and drag the six `.fa` files in.
3. Choose "Assembly" in the Import As menu for each file, select them all, press Import Selected, and run the import.
4. Run the app "Build AssemblySet" and add the six assemblies.
5. Run the app "Classify Microbes with GTDB-Tk - v2.3.2" on that set.
6. Download `GTDB-Tk_classify_wf.zip` from the result.

Galaxy Europe (https://usegalaxy.eu) is another free option. Its tutorial on building MAGs uses both GTDB-Tk and CheckM2, so it can also give the missing completeness and contamination values.

Expect bin 6 to give an unreliable answer on any tool, because it is a mixture.

## What the published study found

With 1,762 participants, the authors reported that neoplasia explained very little of the variation in microbiome composition (R² = 0.0008, p = 0.03). A set of 100 runs without diagnoses cannot confirm or challenge that. A description of composition and data quality is a realistic aim.

## Sources

- ENA study record: https://www.ebi.ac.uk/ena/browser/view/PRJEB91658
- Louca P, et al. Gut microbiome signatures in colorectal neoplasia: a cross-sectional study across neoplasia stages and subtypes. *Gut* 2026. https://doi.org/10.1136/gutjnl-2025-337478
- Kraken2 indexes: https://benlangmead.github.io/aws-indexes/k2
- GTDB, species and genome pages: https://gtdb.ecogenomic.org
- GTDB-Tk method: https://ecogenomics.github.io/GTDBTk/commands/classify_wf.html and https://ecogenomics.github.io/GTDBTk/faq.html
- KBase GTDB-Tk app: https://kbase.us/applist/apps/kb_gtdbtk/run_kb_gtdbtk_classify_wf/release
- KBase upload guide: https://docs.kbase.us/data/upload-download-guide/assembly
- Galaxy MAG tutorial: https://training.galaxyproject.org//topics/microbiome/tutorials/mags-building/tutorial.html
