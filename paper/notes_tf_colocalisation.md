# Could transcription factors bind DNA while they are translated?

Exploratory notes, 28 November 2026. Written with Claude Sonnet 5.5. The expressome geometry that Test 2 builds on (`ctd/gene3d.py`) was written with Claude Opus 5.5. None of this is in the manuscript. Every number below is printed by `python3 paper/quoted_numbers.py` (keys `tf_*`, `cis_*` and `cis6x_*`). Figure: `paper/figures/figS_tf_colocalisation.png`.

## The hypothesis

A transcription factor (TF) whose DNA-binding domain (DBD) has left the ribosome might bind its operator before the chain is released. In bacteria the transcript is attached to the DNA through the RNA polymerase while the gene is transcribed, and the polysome stays near the gene for as long as the RNA does [25 in the manuscript]. A nascent TF that binds a site near its own gene would hold its polysome there and release the finished TF at the target. Selection for this would favour gene orders in which a TF gene lies close to its targets.

In the language of the manuscript the DBD takes the place of the dimerisation interface. A chain can bind only during the window W = (L − 30 − e)/v between the emergence of the DBD, which ends at residue e, and the release of the chain at residue L. A TF with an N-terminal DBD has a long window (LacI: 18 s); a TF with a C-terminal DBD has none (AraC, CRP, OmpR and PhoB: 0 s). This is the prediction that can be tested: the early-exposed TFs should show more colocalisation than the late-exposed ones.

## What is known

- **A precedent, but not a classic TF.** The IS911 transposase binds the ends of its element during translation but not after it, and acts about 200 times more in cis than in trans (Duval-Valentin & Chandler, *Mol. Cell* 44:989, 2011). Its N-terminal DNA-binding domain folds while the chain is still on the ribosome. I found no report of a nascent bacterial TF bound to an operator (a search of Europe PMC and the web; absence in a search is not proof). Höpfler & Hegde (*Mol. Cell* 83:2840, 2023) review cotranslational effects in cis in general.
- **TF genes lie close to their targets.** Regulating operons are closer than expected in *E. coli* (Warren & ten Wolde, *J. Mol. Biol.* 342:1379, 2004). Kolesov et al. (*PNAS* 104:13948, 2007) attribute this to the biophysics of the site search: for a TF with few copies the search can be prohibitively slow unless the gene is close, and they exclude co-regulation and selfish gene clusters as the cause. LacI molecules are distributed according to the position of their gene (Kuhlman & Cox, *Mol. Syst. Biol.* 8:610, 2012), and in models the distance matters for the speed and reliability of regulation (Pulkkinen & Metzler, *Phys. Rev. Lett.* 110:198101, 2013).
- **Evidence against a strong effect.** In a synthetic LacI → YFP network the repression did not depend on the distance between the genes, also when the *lacI* gene lay directly next to its target (Block et al., *Nucleic Acids Res.* 40:8979, 2012). The authors point out that LacI is high-copy and binds fast, and that an effect for other proteins cannot be excluded. LacI is a good test case, since its window is long.

## Test 1: the gene order of *E. coli* TFs

Data: RegulonDB 14.5.1 (binding sites of 230 TFs encoded by one gene), UniProt (DNA-binding regions) and PaxDb 5.0 (abundance). 173 TFs have sites other than their own promoter and 153 of those have an annotated DBD. The null is a gene of the same length at a random place on the circular genome (exact; a random gene of the genome gives the same expectation). `compute_tf_genome.py`.

- **Colocalisation is strong.** Of the 88 TFs with at most three target operons, 43 have a site within 1 kb of their gene (0.08 expected), 51 within 3 kb (0.18), 61 within 10 kb (0.55). The distances are bimodal: 39 of the 88 (44%) have a site inside the gene or within 200 bp of it, 4 at 0.2–1 kb, 8 at 1–3 kb, 10 at 3–10 kb, 4 at 10–30 kb and 23 (26%) beyond 30 kb. Most of the colocalisation is adjacency. RegulonDB probably overstates it, because the function of a TF is often found because it sits next to its targets; this does not depend on the DBD.
- **It does not depend on the window.** TFs whose DBD is outside the ribosome for at least 8 s (n = 41) against less than 3 s (n = 28), at most three target operons, with a site within 1 / 3 / 10 / 30 kb: 54 / 61 / 71 / 80% against 39 / 57 / 71 / 71% (p = 0.16 / 0.39 / 0.47 / 0.19). Over 24 tests (three sets of TFs, two definitions of early and late, four distances) the smallest permutation p-value is 0.16 and none is below 0.05. The rank correlation between window and log distance is −0.10 (p = 0.29, n = 119). With only confirmed and strongly supported interactions the best p-value is 0.09 (57% against 43% within 1 kb).
- **Autoregulation does not depend on it either.** The own promoter is a site in cis within about a kilobase of the polymerase. 44% of the TFs with a long window regulate themselves against 53% with a short window (p = 0.67).
- **Copy number (exploratory; the split was not planned).** Kolesov et al. expect colocalisation to matter for TFs with few copies, and a cis effect of tens of nM (Test 2) is relevant only for those. With about 3×10⁶ proteins per cell (2–4×10⁶ per fL, Milo, *BioEssays* 35:1050, 2013) the median TF has 30 copies, the lower quartile 8, and 51% have fewer than 35 (167 TFs). Fewer copies go with shorter distances, as they predict: Spearman +0.24 (p = 0.02) between copy number and log distance for TFs with at most three target operons, and 79% against 50% within 10 kb below and above 35 copies. But where the hypothesis predicts the window effect, among the low-copy TFs, the late-domain TFs are the closer ones: within 10 kb 65% of the early (n = 40) against 83% of the late TFs (n = 29). Among the abundant TFs the early ones are closer (70% against 33% within 10 kb, n = 20 and 15, p = 0.02 for at most ten target operons; p = 0.36 with all TFs). I count this against the prediction, not as a finding.
- **What this means.** TFs whose DBD emerges last are as close to their targets as those whose DBD emerges early, so co-translational binding is not needed to explain the colocalisation. It cannot be excluded either. The 1-kb contrast points in the predicted direction in all the comparisons (+7 to +14 percentage points), but these are not independent and none is significant. The window is a property of the *family* in *E. coli* (early: LysR, LacI, DeoR, IclR, GntR; late: AraC, NtrC, LuxR, response regulators), so the test compares families, not a dose-response; no family has enough members of both kinds for a contrast within it. A difference of 15 percentage points between groups of this size would need about 170 TFs per group, more than one genome has.

## Test 2: how large could the effect be?

The effective concentration of the N-terminus of a nascent chain (160 exposed residues) at a binding site on the DNA of its own gene, in nM, from the expressome of PDB 6ZTJ and worm-like DNA with a persistence length of 50 nm, as in `ctd/gene3d.py` (`ctd/cis3d.py`, `compute_cis3d.py`). The ribosome is coupled to the polymerase or tethered to it by 360 nt of RNA, and the site lies upstream or downstream. A DBD at the N-terminus meets its site at this concentration. 4×10⁵ arrangements per cell; ± is the standard error over batches.

| base pairs between polymerase and site | coupled, downstream | coupled, upstream | 360 nt behind, downstream | 360 nt behind, upstream |
|---|---|---|---|---|
| 100 | 0.04 ± 0.01 | 13 ± 1 | 1868 ± 37 | 2776 ± 43 |
| 200 | 134 ± 8 | 630 ± 28 | 304 ± 13 | 473 ± 18 |
| 400 | 106 ± 7 | 116 ± 14 | 103 ± 8 | 111 ± 10 |
| 800 | 56 ± 5 | 65 ± 10 | 75 ± 7 | 60 ± 6 |
| 1600 | 27 ± 5 | 37 ± 7 | 29 ± 5 | 33 ± 5 |
| 3200 | 14 ± 3 | 13 ± 5 | 10 ± 2 | 9 ± 2 |

- **Beyond 0.4 kb the geometry hardly matters.** The four columns agree, and with the second expressome (PDB 6X7K) the coupled values are 120 and 134 nM (downstream, upstream) at 0.4 kb, 78 and 71 nM at 0.8 kb, and 25 and 25 nM at 1.6 kb. The values are the looping probability of the DNA: 100 nM at 0.4 kb, 60–75 nM at 0.8 kb, about 30 nM at 1.6 kb and 10 nM at 3.2 kb, falling as d^−3/2 beyond (0.5 nM at 30 kb, extrapolated). They are far below the micromolar that one might guess for a nascent chain tethered at its gene.
- **Closer than 0.4 kb it depends on the arrangement.** A ribosome tethered by 360 nt of RNA reaches a site 100 bp away at 1.9–2.8 µM. A ribosome coupled to the polymerase cannot reach a site 100 bp downstream (0.04 nM, the DNA is stiff) or upstream (13 nM); at 200 bp the values range from 134 to 630 nM, depending on the side and the structure (339 and 668 nM with PDB 6X7K).
- **The length of the chain hardly matters:** 44, 56 and 64 nM at 0.8 kb for 100, 160 and 250 residues.
- **In copies per cell** (one copy in 1 fL is 1.7 nM) 100 nM is 60 copies. Taking the same binding rate constant for the nascent and for the free TF, the gain over a freely diffusing TF with the lower-quartile 8 copies (13.5 nM) is 8-fold at 0.4 kb, 4- to 6-fold at 0.8 kb, 2-fold at 1.6 kb and none at 3.2 kb. For the median TF (30 copies, 50 nM) it is 2-fold, 1.1- to 1.5-fold and 0.5- to 0.7-fold, and nothing beyond. Closer than 0.4 kb the gain can be much larger or nil, depending on the arrangement: for the lower-quartile TF 10- to 50-fold at 200 bp, and up to 200-fold at 100 bp with a tethered ribosome, but nil at 100 bp downstream of a coupled one.
- **Which distance counts.** When the DBD, ending at residue e, is outside the ribosome, the polymerase has transcribed at least 3(e + 30) nucleotides (0.3 kb for e = 60), and further for later ribosomes. For a site next to the start of the gene the relevant distance is therefore 0.4–1 kb or more, not the distance between the gene and the site.
- **Not included:** the supercoiling and compaction of the chromosome and the other proteins on the DNA, which change how often DNA at a distance of kilobases comes back to the polymerase, and the affinity of the nascent DBD.

## Assessment

- The hypothesis is physically possible and has a precedent. In the best case, a TF with few copies and a site within about a kilobase of its transcribing polymerase gains about 8-fold; a typical TF gains 1- to 2-fold. A protein at about one copy per cell (1.7 nM) would gain 60-fold at 0.4 kb and more closer by, which is the order of the 200-fold cis preference of IS911; I do not know the copy number of that transposase, so this is a consistency check and not a calibration.
- The gene order of *E. coli* TFs gives no sign of it, and among the low-copy TFs, where it should show, the contrast goes the other way. The one synthetic test I know of (Block et al.) found no distance effect for LacI, which is what Test 2 predicts for a repressor that is abundant.
- The missing number is the affinity of a *monomeric* nascent DBD for its half site. Most bacterial TFs bind as dimers, and a nascent chain has no partner until another chain from the same polysome reaches it, which in the manuscript's model happens late for C-terminal interfaces. LacI and TetR have an N-terminal DBD and a C-terminal dimerisation domain, so their DBD is exposed early and alone.

## What we could do next

1. **A larger comparative test** (about two days). Orthologous TF–site pairs in hundreds of genomes (for example from RegPrecise), with the exposure window of each DBD. This gives the power for effects of 10 to 15 percentage points and still confounds family with window; the window varies within a family only in a few families.
2. **An experiment** that separates the mechanism from the family. In a synthetic circuit with a low-copy TF: vary the distance between the TF gene and its operator from 0.2 to 3 kb, and remove or lengthen the window by moving the DBD to the C-terminus or by adding a C-terminal tag of 150 residues. The prediction is a distance dependence only with the long window, and only at low copy number. In vitro: ribosome-nascent chain complexes of LacI(1–n) stalled at different lengths, with and without operator DNA, as in the IS911 work.
3. **A model step** (about a day). Treat binding sites as DNA objects in the locus simulation, so that a nascent chain can bind its site, and compute the effect on the fraction of co-translational dimers and on the nonlinearity of the circuits of section 2.6.
4. **A paragraph in the discussion** of the manuscript, with the numbers of Tests 1 and 2. This is what I would do now; items 1 to 3 only if the TF question becomes a paper of its own.

## Data and licences

RegulonDB data are free for academic and non-commercial use and may not be integrated into other databases without the consent of CCG-UNAM, so they are downloaded by `python3 fetch_data.py tf` into `data/raw/` (not tracked by git) and are not redistributed here; the per-TF table that the analysis writes (`results/tf_genome_table*.pkl`) is not tracked either. PaxDb abundances are downloaded in the same way. UniProt is licensed CC BY 4.0. References: Salgado et al., *Nucleic Acids Res.* 52:D255 (2024) for RegulonDB; The UniProt Consortium, *Nucleic Acids Res.* 53:D609 (2025); Huang et al., *Mol. Cell. Proteomics* 22:100640 (2023) for PaxDb.

## Regenerate

    python3 fetch_data.py tf                  # RegulonDB tables, UniProt features and PaxDb abundances
    python3 compute_tf_genome.py              # Test 1 (about 1 minute); add CS for confirmed and strong evidence only
    python3 compute_cis3d.py                  # Test 2 (about 40 minutes on one core); add 6X7K for the second structure
    python3 paper/make_figures.py fig_tf      # figS_tf_colocalisation.png
    python3 paper/quoted_numbers.py           # every number above
