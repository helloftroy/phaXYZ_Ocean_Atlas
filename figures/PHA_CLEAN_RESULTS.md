# PHA Gene Family Atlas: Verified Results

This document covers the ocean-metagenome PHA (polyhydroxyalkanoate) pathway gene search — 15 gene families, searched against a global ocean gene catalog, with every recruiting reference sequence individually verified against UniProt and InterPro before being counted. It documents the current, verified state of the dataset going forward.

## 1. Setup

### 1.1 Reference sequences: how each family's search bait was assembled

Each of the 15 PHA pathway gene families (phaA, phaB, phaC, phaD, phaE, phaF, phaG, phaI, phaJ, phaP, phaQ, phaR_regulator, phaR_synthase, phaY, phaZ) is defined in `config/family_definitions.yaml` by: its known UniProt gene-name aliases (e.g. phaA/phbA), a set of free-text protein-name search phrases (e.g. "acetyl-CoA acetyltransferase," "acetoacetyl-CoA reductase"), and — where the family has one — a BRENDA EC-number seed (e.g. phaA=EC 2.3.1.9, phaB=EC 1.1.1.36). Two families that share the literal gene name "phaR" for genuinely different proteins — the class III/IV PHA synthase small subunit (phaR_synthase) and the PHA-responsive transcriptional autorepressor (phaR_regulator) — are kept as deliberately separate families, disambiguated by required co-occurring text (phaR_synthase requires "synthase"/"class IV"/"PhaRC" context; phaR_regulator requires "regulator"/"repressor"/"transcriptional" context).

Candidate sequences were pulled from BRENDA (by EC number, where applicable) and UniProt (by gene name and protein-name phrase), then reduced to non-redundant representatives at 95% identity / 90% coverage (`mmseqs easy-cluster --min-seq-id 0.95 -c 0.90 --cov-mode 0`) — one query FASTA per family, headers carrying only the protein accession.

### 1.2 Target database

The search target is **OMDBv2.0_AA_G_NR100** — the Ocean Microbiomics Database's amino-acid gene catalog, dereplicated to 100% identity. Target IDs throughout this project (e.g. `OMDBv2.0_AA_G_NR100_000103673917`) trace directly to entries in this catalog, each ultimately resolvable back to a specific metagenome-assembled genome (MAG) or isolate genome, its GTDB taxonomy, and its sample's collection metadata (location, depth, ecosystem type).

### 1.3 Search

Each family's query set was searched against the target database with MMseqs2 (GPU-accelerated build):

```
mmseqs search <query_db> <omdb_target_db> <result_db> <tmp> \
    -s 7.0 -e 1e-5 -c 0.0 --max-seqs 10000 --alignment-mode 3 --gpu 1

mmseqs convertalis <query_db> <omdb_target_db> <result_db> <hits.tsv> \
    --sub-mat aa:blosum62.out --format-mode 4 --translation-table 1 \
    --gap-open aa:11 --gap-extend aa:1 \
    --format-output query,target,evalue,bits,pident,alnlen,qstart,qend,qlen,tstart,tend,tlen,qcov,tcov
```

Sensitivity 7.0 (MMseqs2's most sensitive setting) and coverage 0.0 at search time were deliberate: coverage is filtered downstream per-analysis rather than at the alignment step, so fragmentary hits (partial gene calls, contig edges — common in MAG data) aren't silently discarded before they can even be evaluated. Every family's target hits were then collapsed to one row per target (`<family>_unique_targets_with_metadata.tsv`): the best-scoring reference match (`best_query`), its identity/coverage/E-value, and the target's resolved genome/taxonomy/sample metadata.

### 1.4 Cross-referencing every reference for accuracy

Before any hit was counted, the reference sequence that recruited it (`best_query`) was independently verified — not assumed correct because it originated from the curated BRENDA/UniProt retrieval above. For every one of the roughly 9,600 distinct reference sequences that ever recruited a hit across all 15 families:

1. **UniProt annotation retrieved directly** (protein name, organism, sequence length) — not taken from the original retrieval's own labeling, which turned out to be unreliable for a meaningful share of references (a real, recurring bacterial gene-naming collision: a multi-subunit ion-transport operon, unrelated to PHA metabolism, happens to also be historically abbreviated "Pha" with subunits lettered A–G, colliding one-for-one with this project's own phaA–phaG gene names).
2. **InterPro/Pfam domain composition checked for every reference, not just a sample** (not name text alone) — this is the step that catches a reference whose *name* looks right but whose actual domain architecture doesn't match. Each of the ~9,600 references was resolved to its full InterPro match set and checked against a confirmed-good marker-domain signature for its family (e.g. IPR011283 specifically for phaB's acetoacetyl-CoA reductase, IPR002155 for phaA's thiolase fold, IPR010134 for the real PhaR autorepressor) and against a confirmed-bad list of unrelated domain families (AraC-type regulators, the antiporter-subunit domains, phenylacetate-pathway enzymes, polyketide/fatty-acid synthase domains, and others). This caught references with generic, non-specific names (e.g. "PhaR protein," "PhaD protein," "PhaF2 protein," even one literally named "Pesticidal protein Cry1Ba") that were, on inspection, a structurally unrelated protein family wearing a misleading label — and, in the other direction, recovered several genuine references that generic wording alone hadn't confidently matched.
3. **Cross-checked against this project's own `config/family_definitions.yaml`** identity for that family, so a real PHA-pathway protein recruited under the *wrong* family (e.g. a genuine depolymerase reference filed as phaD) was also caught, not just outright non-PHA contamination.

References that failed this check were added to an exclusion list (`FAMILY_BAD_QUERIES` in `phaatlas/pipeline/pathway_architecture.py`) and every target they recruited was removed from that family's counts. The genome × gene-family matrix and every count in this document reflect that corrected, verified reference set.

## 2. Verified family scope

Genomes with at least one verified hit, per family, out of the full ocean-genome dataset searched:

| Family | Role | Genomes (verified) |
|---|---|---|
| phaZ | PHA depolymerase | 156,495 |
| phaB | Acetoacetyl-CoA reductase | 174,573 |
| phaA | β-ketothiolase | 184,489 |
| phaJ | (R)-specific enoyl-CoA hydratase | 86,056 |
| phaC | PHA synthase | 31,464 |
| phaR_regulator | PHA-responsive transcriptional regulator | 20,292 |
| phaF | Granule-associated phasin/regulator | 19,902 |
| phaY | Intracellular PHA oligomer hydrolase | 18,375 |
| phaP | Phasin (granule surface protein) | 16,097 |
| phaG | Fatty-acid-synthesis-to-PHA precursor transacylase | 4,995 |
| phaE | Class III synthase partner subunit | 3,167 |
| phaI | Phasin | 5,153 |
| phaQ | Regulatory protein | 6,323 |
| phaR_synthase | Class III/IV synthase partner subunit | 464 |
| phaD | Regulatory protein | 823* |

\* phaD's verified count is small because essentially none of the reference sequences originally retrieved for it turned out to be genuine matches to its defined identity ("PHA regulatory protein PhaD") — every high-volume candidate resolved, on inspection, to a different protein. The 823 genomes retained here come from the long tail of lower-volume references that did check out; this family should be treated as sparse/exploratory going forward rather than well-characterized, pending a fresh, more targeted reference search specifically for phaD.

**phaC's count dropped from 68,424 to 31,464 on 2026-09-22**, after a deeper, direct InterPro-domain re-verification found the original reference audit (§1.4, an initial 67-accession exclusion list) was not exhaustive for phaC specifically. Root cause: the tooling used to re-check reference queries against real domain data had a positive-marker check defined for every other family except phaC itself, so phaC references only ever got a negative/blacklist check — which a differently-wrong protein (e.g. a misannotated acyl-CoA synthetase, or a real PhaC fused to an unrelated domain, with the fusion partner dominating most of its recruited hits) passes easily. A full direct UniProt/InterPro check of all 1,867 previously-accepted phaC references (not just recruitment statistics) found 152 more that lack the confirmed PHA-synthase marker domain (IPR051321), each individually spot-verified against live UniProt records. `FAMILY_BAD_QUERIES["phaC"]` is now 219 accessions (was 67); every phaC-derived number in this document from here on reflects the corrected set. See §3 for how concentrated the removed genomes were in the weak-evidence tiers.

phaM (granule/nucleoid protein) returned zero hits in the original search and is not yet meaningfully represented in this dataset.

**Headline counts to report: 38,744 phaC-positive genomes out of 274,282 sampled (14.1%), carrying 33,770 distinct QC-passing phaC proteins in 4,344 clusters at 70% identity.** The protein count is 19 lower than the 33,789 quoted in §9.8 because §9.12's structural audit later removed 19 candidates with no plausible catalytic triad.

**Why the genome count is 38,744 and not the 31,464 most of this document uses.** The metadata join records at most 5 genomes per identical protein (`max_genomes_per_target = 5`, `phaatlas/pipeline/omdb_metadata.py`), and `genome_family_matrix.tsv` is built from that capped table. 1,404 of the 33,770 QC-passing phaC proteins are carried by more genomes than the table lists, so **7,298 genomes that really do carry a QC-passing phaC were recorded phaC-negative.** The uncapped protein-to-genome membership list (`phaC_all_genomes_from_nr100_clusters.tsv`) gives 38,744 — the figure §7's accumulation curves had already been using, and the source of the "unreconciled discrepancy" those sections previously flagged. 38,744 is the count to quote. Figures built on the 31,464 set were left as drawn, since every conclusion they support is about composition or relative rate and none of them moves; the one exception was the UpSet plot (§5.1), which shows phaC absence directly and was rebuilt. The same cap applies to every other family in the table above, so all 15 counts are lower bounds; the size of that under-count was not measured. §13 adds a second, smaller under-count from a different cause (181 QC false negatives).

## 3. phaC evidence tiers: catalytic triad, HMM, and verified pathway context

**Rebuilt 2026-09-22 against the corrected 31,464-genome phaC set (§2).** For all 31,464 verified phaC genomes, five evidence tiers were built, strongest evidence first and mutually exclusive:

1. **Catalytic triad complete** — the Cys-Asp-His catalytic triad (confirmed via P23608/Cupriavidus necator PhaC1 numbering: Cys319 in a G-x-C-x-G lipase-box-like motif, Asp480, His508) is present at all three expected positions, located by projecting every target onto the project's own 625-column PhaC profile HMM via `hmmalign`.
2. **HMM-supported (no triad)** — hits at least one of 6 independently-built PhaC profile HMMs (Pfam PF07167, this project's own 822-sequence model, NCBIFam TIGR01838/01839/01836 for Class I/II/III, PANTHER PTHR36837) but the triad wasn't resolvable (usually because the alignment doesn't reach that far — see below).
3. **No HMM/triad, ≥5 other PHA genes** — no direct protein-level confirmation, but the genome carries 5 or more *other, individually verified* PHA pathway genes (§1.4's reference audit applied to every family, not just phaC).
4. **No HMM/triad, 1–4 other PHA genes** — same, with fewer supporting genes.
5. **phaC only** — no HMM hit, no triad, and no other verified PHA pathway gene in the genome at all.

![evidence tiers](phac_verified_triad_hmm_pathway_groups.png)

| Tier | Genomes | % |
|---|---|---|
| Catalytic triad complete | 28,407 | 90.3% |
| HMM-supported (no triad) | 3,030 | 9.6% |
| No HMM/triad, ≥5 other PHA genes | 12 | 0.04% |
| No HMM/triad, 1–4 other PHA genes | 15 | 0.05% |
| phaC only | 0 | 0.0% |

**This is a dramatically different picture than the pre-fix version of this table** (which read 42.0% / 5.5% / 6.8% / 43.9% / 1.8%). The three weak-evidence tiers — which together held 52.5% of the dataset before the phaC reference-query fix (§2) — have collapsed to 27 genomes total (0.09%), and the strong-evidence tiers now cover 99.9% of the dataset. This is not a coincidence or a methodology change: it is the direct, mechanical consequence of removing 152 phaC reference queries that lacked the real PHA-synthase domain. A genome whose only "phaC evidence" was a weak partial match to one of those misannotated/fusion references never had real HMM or triad support to begin with — removing that genome from the dataset doesn't change its tier, it removes exactly the kind of case that used to populate the weak tiers. **The entire premise of §6 (structure prediction to resolve tiers with no direct evidence) is now moot at its original scale** — there are 27 such genomes left, not the ~35,900 (52.5%) the structure-prediction pipeline was built to handle. See §6 for how that section is being revised.

### Taxonomy

| Tier | Distinct phyla | Distinct genera | % Pseudomonadota |
|---|---|---|---|
| Catalytic triad complete | 42 | 2,002 | 86.0% |
| HMM-supported (no triad) | 36 | 644 | 77.8% |
| ≥5 other PHA genes | 3 | 7 | 50.0% |
| 1–4 other PHA genes | 6 | 12 | 60.0% |
| phaC only | — | — | (0 genomes) |

![phylum composition](phac_verified_group_phylum_composition.png)

The two statistically meaningful tiers (triad-complete and HMM-supported, 31,437 of 31,464 genomes) still show the same qualitative pattern as before — direct protein evidence skews Pseudomonadota-heavy (86.0%), consistent with the reference set's own taxonomic origin. **The bottom three rows are no longer meaningful percentages** — at n=12, n=15, and n=0, "50.0% Pseudomonadota" and "60.0% Pseudomonadota" describe 6/12 and 9/15 genomes respectively, not a real distribution; the phylum-composition figure's bottom bars should be read as "here are the handful of remaining unresolved genomes," not as population statistics. The 27 residual genomes span only 3-6 phyla combined (Pseudomonadota, Desulfobacterota, Chloroflexota, Actinomycetota, Thermoproteota, Campylobacterota, Halobacteriota) — small enough now to list individually rather than summarize; see `figures/scripts/plot_phac_triad_hmm_pathway_groups.py`'s companion analysis output for the full genome ID list.

### Location / habitat

Marine-sponge-tissue representation by tier, against the corrected dataset-wide baseline (8.31%, up from the pre-fix 6.5% — the baseline itself shifted because sponge-tissue genomes were not disproportionately among the excluded ones):

| Tier | Marine sponge tissue | vs. baseline |
|---|---|---|
| Catalytic triad complete (n=28,407) | 8.56% | 1.03x |
| HMM-supported, no triad (n=3,030) | 5.87% | 0.71x |
| ≥5 other PHA genes (n=12) | 25.0% | 3.0x (n=3 sponge genomes — not a real rate) |
| 1–4 other PHA genes (n=15) | 0.0% | 0x (n=0 — not a real rate) |

**The sponge-tissue story from the pre-fix version of this document (§3's old "sponge signal reverses" finding) is now essentially gone for the two tiers large enough to measure.** Both meaningful tiers sit close to baseline (1.03x, 0.71x) — nowhere near the earlier 1.32x/0.62x split, and nowhere near the original pre-audit "≥5 other genes ⇒ sponge-enriched" claim either. This is consistent with the emerging pattern across this whole reference-query saga: apparent ecological/taxonomic enrichment in the *weak-evidence* tiers has repeatedly turned out to be an artifact of which specific mislabeled or promiscuous references happened to be recruiting hits in those tiers, not a real biological signal — and each round of reference cleanup has made that specific signal weaker, not stronger. Read the flat 1.03x/0.71x result as the more trustworthy one.

Depth: median resolved depth is 10 m (triad-complete, n=10,003/28,407 with depth data) and 20 m (HMM-supported, n=1,216/3,030), both reaching to hadal-trench depths (max 10,899 m and 9,697 m respectively) at similar rates (~6-7% below 1,000 m in both tiers) — unchanged in character from the pre-fix finding that depth does not track evidence tier.

**Files:** `figures/scripts/plot_phac_triad_hmm_pathway_groups.py`, `figures/scripts/plot_phac_verified_group_phylum.py`; `/tmp/phac_verified_triad_hmm_group.pkl` (genome → tier label, 31,464 entries, rebuilt 2026-09-22) and `/tmp/verified_phac_genome_targets.pkl` (genome → verified target_ids, re-filtered against the current 219-accession exclusion list at classification time rather than trusted as pre-filtered — see that script's docstring) if continuing this analysis.

## 4. Sequence evidence against the full audited reference set

**Rebuilt 2026-09-22 against the corrected candidate and reference sets.** Every verified phaC target was searched against all 1,723 audited references (down from 1,875 — all 152 accessions excluded by §2's phaC fix were themselves part of this reference set, confirmed by direct header comparison; this needed correcting on both sides, not just the candidate side) with MMseqs2 (`-s 7.0 -e 1e-5 -c 0.0`), and reduced to its single best hit by bit score. Reused the existing raw mmseqs2 hits table rather than re-running the search — verified that filtering it on both the corrected query side and the corrected reference side is equivalent to having searched against a clean reference set from the start (`catalytic_domain/build_sequence_evidence_table.py`). For each of the 33,780 verified targets with a surviving hit this gives: protein length, the matched reference's own accession and length, %identity, alignment length, E-value, query/target coverage, and the query-to-reference length ratio — the full table is `catalytic_domain/phac_sequence_evidence.tsv`.

![identity vs coverage](phac_pident_vs_coverage.png)

The scatter above shows every point at once but overplots into a solid mass at this n (33,780 points) — the violin view below separates identity from coverage per tier and makes the actual shape of each distribution, not just its density, legible. **Two of the five tiers are now tiny (n=9 and n=14, per §3) — read their violins as individual remaining cases, not population estimates:**

![evidence violins](phac_evidence_violins.png)

The two main tiers now show noticeably higher median identity than before the fix (62.2% and 65.1%, up from the pre-fix 53.2%/48.0%) — a direct effect of cleaning the reference side too: a candidate's best hit is no longer dragged down by matching one of the 152 weak/misannotated references, since those are gone from the search entirely.

Six metrics, median per tier, from the same evidence table:

| Tier | n (with hit) | Median %identity | Median qcov | Median tcov | Median alignment length | Median candidate length | Median reference length | Median length ratio (candidate/reference) |
|---|---|---|---|---|---|---|---|---|
| Catalytic triad complete | 30,810 | 62.2% | 97.8% | 96.0% | 543 aa | 563 aa | 591 aa | 1.00 |
| HMM-supported (no triad) | 2,947 | 65.1% | 97.8% | 40.7% | 209 aa | 217 aa | 559 aa | 0.43 |
| ≥5 other PHA genes | 9 | 36.3% | 85.2% | 33.5% | 266 aa | 284 aa | 809 aa | 0.39 |
| 1–4 other PHA genes | 14 | 51.0% | 85.2% | 22.3% | 146 aa | 254 aa | 809 aa | 0.35 |
| phaC only | 0 | — | — | — | — | — | — | — |

(No-hit-at-all rate per tier: 0.0% / 0.0% / 0.0% / 12.5% — the last is 2 of 16 candidate targets in a 14-genome tier, not a stable rate.)

**The picture here changed in a way worth being direct about: this is no longer "two confident tiers vs. three unresolved ones with a distinct but real signature."** With only 9 and 14 targets left in the two weak tiers, the earlier finding — unresolved candidates match a large fraction of a reference's length despite low identity, evidence for divergent-but-real phaC rather than short spurious fragments — can't be evaluated as a population pattern anymore; there simply isn't a population left to show it. What can still be said: both tiny tiers keep reasonable query coverage (85.2% each) and non-trivial identity (36-51%, actually *higher* than either tier managed pre-fix), and their target coverage is low (22-34%) for the same reason the HMM-supported tier's is (43-shorter candidates relative to typically ~800aa references, likely genuinely partial gene calls) — consistent with real-but-fragmentary calls rather than a flag for further suspicion, but this is now a statement about 23 individual genomes, not a dataset-wide trend.

**Files:** `catalytic_domain/phac_sequence_evidence.tsv` (33,780 rows), `catalytic_domain/build_sequence_evidence_table.py`, `figures/scripts/plot_phac_pident_coverage.py`, `figures/scripts/plot_phac_evidence_violins.py`, `catalytic_domain/audited_search/` (mmseqs2 databases/results, reused as-is), `structure_prediction/audited_reference_set.faa` (stale — still 1,875 sequences including the 152 that need dropping; not yet rebuilt, deferred with §6).
## 5. Ecology, geography, and taxonomy: the full figure set, rebuilt

**Rebuilt twice now** — once after the original 67-accession reference-query audit, and again on 2026-09-22 against the deeper 219-accession phaC fix (§2). Most figures below rebuild automatically (they import `figures/scripts/_phac_qc.py`, now at the full 219-accession exclusion list, so rerunning picks up the correction with no other changes); a few depend on intermediate files (`phaC_cluster0.7_cluster_ecology.tsv`) that needed regenerating first via the `cluster-ecology` CLI command, which reads its exclusion list directly from `pathway_architecture.py` and so is itself always current. Several findings below changed *again*, sometimes more dramatically than the first correction — flagged as such throughout.

### 5.1 Taxonomic host-specificity

**UpSet plot** (`figures/phaC_upset.png`; `figures/scripts/plot_upset.py`) — gene-family co-occurrence pattern across all 15 PHA families. **Rebuilt 2026-10-06**, because this is the one figure whose right-hand half asserts phaC *absence*, so both under-counts in this document hit it directly. It no longer reads `architecture_summary.tsv`; architectures are rebuilt from `genome_family_matrix.tsv` with phaC presence taken instead from the uncapped membership list (§2) plus the triad-complete hits of the missed-synthase search (§13). That gives **39,160 phaC-positive genomes in 618 distinct architectures**, 7,714 of them invisible as phaC carriers in the capped matrix the figure previously used.

The right-hand group is now the population it claims to be: **3,551 genomes with more than 5 other PHA genes and no synthase found by any method**, in 183 architectures, 3,544 of which had their entire proteome searched with validated synthase queries and came back empty. The top such combination is phaA+phaB+phaF+phaJ+phaR_regulator+phaZ at **920 genomes** — core biosynthesis, mobilization and regulation with no synthase, the "1–4 other genes" pattern of §3 recurring at the whole-pathway level. Earlier versions of this figure put that combination at 1,043 and then 1,010 genomes; the drop is the two corrections removing genomes that do have a phaC. The other 14 families still come from the capped matrix and remain lower bounds.

**Host-phylum specificity, radial plots** (`figures/phac_taxonomy_radial.png`, `_detailed.png`) — for each phaC cluster (70%-identity mmseqs grouping), is it found in genomes from only one bacterial/archaeal phylum, or does it span multiple? **97.6% of clusters (4,245 of 4,349) are single-phylum** — up slightly from the first-audit figure of 96.8%, but note the *cluster universe itself* shrank hard (4,349 vs. 11,775) since so many clusters were built partly or wholly from now-excluded weak/misannotated hits and lost some or all of their members. 38 distinct phyla appear in the detailed version (down from 92), all shown individually.

**What the multi-phylum ~2.5% actually are (re-checked 2026-10-05, `figures/scripts/analyze_phac_cluster_phylum_breadth.py`): large single-phylum clusters with one or two stray genomes, not lineages shared between phyla.** Recomputed under current QC: 4,237 of 4,344 clusters (97.5%) are single-phylum, 107 (2.5%) span more than one (97.6% / 104 when restricted to the canonical phaC-positive genomes of §2). Those 107 clusters are not one-offs — they touch 12,525 of 38,743 phaC-positive genomes (32%) and include the largest clusters in the dataset — but only 202 genomes (0.5%) sit outside their cluster's dominant phylum. 95 of the 107 have just 1-2 out-of-phylum genomes (the largest: 1,200 Pseudomonadota + 1 Bdellovibrionota); only 2 clusters have at least 10 genomes with 20% or more outside the dominant phylum. The genome-level statement is therefore the stronger one: 99.5% of phaC-positive genomes carry a cluster within that cluster's dominant phylum. Whether the strays are real transfer or mis-binned MAG contigs was not checked. The two Thermoproteota clusters in the promiscuous-cluster paragraph below (`...117564048`, `...022439766`) remain the nearest thing to genuinely shared: each carries 15-25 genomes from other phyla.

**phaC prevalence by phylum** (`figures/phac_prevalence_by_phylum.png`, top-10 version `_top10.png`; `figures/scripts/plot_phac_prevalence_by_phylum.py`) — the companion to the radial tree: % of *all* sampled genomes in each phylum that carry phaC, with a 95% Wilson interval, against the dataset-wide rate of 11.5% (31,464 / 274,282). The denominator is every OMDB genome, not `genome_family_matrix.tsv` (which only lists the 241,864 genomes with at least one PHA-family hit and would overstate prevalence); taxonomy for the other 32,418 genomes was fetched from the OMDB batch API (`figures/scripts/fetch_all_genome_taxonomy.py` → `omdb_all_genome_taxonomy.tsv`, 16 genomes left without a phylum). Of the 25 phyla with at least 500 genomes, five are enriched: Myxococcota 38.6% (337/873), Thermoproteota 22.1% (1,189/5,375), Pseudomonadota 21.6% (26,798/123,956), SAR324 20.8% (540/2,597), Desulfobacterota 16.5% (337/2,039). The other 20 are below the dataset-wide rate, including heavily sampled phyla where phaC is nearly absent: Bacteroidota 0.2% (95/42,456), Thermoplasmatota 0.1% (18/14,315), Marinisomatota 0.2% (15/8,195), Cyanobacteriota 1.0% (75/7,652). Pseudomonadota supplies 85% of all phaC-positive genomes but is only about twice the average rate; Myxococcota is the most enriched lineage.

**Prevalence vs. contribution, one bubble per phylum** (`figures/phac_prevalence_vs_contribution.png`; `figures/scripts/plot_phac_prevalence_vs_contribution.py`) — built as a possible replacement for the dot-and-interval chart above, since it shows two things at once: x = % of the phylum's sampled genomes carrying phaC, y = the phylum's share of all phaC-positive genomes (log scale), bubble area = distinct phaC clusters found in it. It separates "common within the lineage" from "supplies most of the dataset": Pseudomonadota holds 85.2% of phaC-positive genomes and 3,598 clusters at 21.6% prevalence; Myxococcota has the highest prevalence (38.6%) but 1.1% of phaC-positive genomes and 214 clusters. Thermoproteota (22.1%) and SAR324 (20.8%) are as prevalent as Pseudomonadota but carry only 27 and 14 clusters. No confidence intervals are drawn on this one.

**Synthase class (I-IV) by phylum** (`figures/phac_class_by_phylum.png`; `catalytic_domain/classify_phac_synthase_class.py`, `figures/scripts/plot_phac_class_by_phylum.py`) — no per-protein class call existed before this; the validated tables only record which class models a protein hit, and 14,361 proteins hit all three. Each of the 33,770 QC-passing proteins was scored against the three NCBIFam class models (TIGR01838 class I, TIGR01839 class II, TIGR01836 class III) and given the best-scoring one. There is no class IV model: class III and IV are the same short synthase type, so a class-III-type protein is called III if its genome has phaE, IV if it has phaR_synthase and no phaE, and "III/IV, no partner found" otherwise. Over 51,337 phaC gene copies: class I 54.8%, II 6.5%, III 6.1%, IV 0.9%, III/IV with no partner 30.6%, unassigned 1.2%. Firm calls agree with known biology — Pseudomonadota 59% class I, SAR324 97% class I, Thermoproteota 77% class III, Desulfobacterota 66% class III, Bacillota 69% class IV. **Two limits on how far to trust it:** only 45.5% of gene copies score above their model's trusted cutoff (the rest are best-match calls), and the "no partner found" bucket could be a missed partner gene in an incomplete MAG or a divergent synthase that merely fits the shortest model best — Myxococcota is 90% in that bucket and should not be read as class III/IV. Whether to redraw with confident calls only is undecided.

**Files:** `figures/scripts/plot_phac_prevalence_vs_contribution.py`, `figures/phac_prevalence_vs_contribution.png`/`.pdf`/`.tsv`; `catalytic_domain/classify_phac_synthase_class.py`, `catalytic_domain/phac_synthase_class.tsv`, `figures/scripts/plot_phac_class_by_phylum.py`, `figures/phac_class_by_phylum.png`/`.pdf`/`.tsv`; `figures/scripts/analyze_phac_cluster_phylum_breadth.py`, `figures/phac_cluster_phylum_breadth.tsv`; `figures/scripts/fetch_all_genome_taxonomy.py`, `PHA_bioprospecting/omdb_search/results/omdb_all_genome_taxonomy.tsv`; `figures/scripts/plot_phac_prevalence_by_phylum.py`, `figures/phac_prevalence_by_phylum.png`/`.pdf`/`.tsv`, `figures/phac_prevalence_by_phylum_top10.png`/`.pdf`/`.tsv`.

**Same radial layout, with a multi-copy-prevalence ring added** (`figures/phac_taxonomy_radial_multicopy.png`) — an independent metric attached to the same phylum leaves, not a variant of the cluster-count one: outer teal bars show the % of that phylum's phaC-positive *genomes* (not clusters) carrying ≥2 phaC copies (section 9's corrected multi-copy analysis, both QC corrections applied), scaled 0-60% with dotted 20/40/60% reference rings. Real, substantial spread visible at a glance: Desulfobacterota_B (52.6%), Desulfobacterota (50.6%), Muiribacteriota (48.0%), and Myxococcota (47.8%) carry the longest bars, while Bacteroidota (3.2%), Verrucomicrobiota (5.6%), and Thermoplasmatota (0.0%, n=18) barely register — the same phylum-level spread §9 already reported in table form, now sitting directly next to each phylum's own cluster-diversity dot instead of in a separate figure, making it easy to see that the two metrics don't obviously track each other (Pseudomonadota, by far the largest dot, sits at a middling 41.0% multi-copy rate; several small-dot phyla like Muiribacteriota and Desulfobacterota_B have disproportionately high bars).

**The same ring, moved onto the order-level detailed tree** (`figures/phac_taxonomy_radial_detailed_multicopy.png`) — 104 bars instead of 19, one per leaf of the Phylum→Class→Order tree (`phac_taxonomy_radial_detailed.png`'s own structure, unchanged: all 38 phyla, top 3 classes/phylum, top 2 orders/class, the remainder folded into "N smaller..." leaves), each showing that exact order's (or folded bucket's) own genome-level multi-copy rate rather than its parent phylum's average. **The phylum-level averages turn out to hide large within-phylum swings.** Pseudomonadota's own 41.0% average spans everything from 0.0% (Magnetococcales, n=3) to 50.5% (Alphaproteobacteria's "76 smaller orders" bucket, n=7,745) — and its two largest, best-sampled individual orders land on opposite sides of that average: Rhodobacterales (n=7,206) at just 27.4%, Pseudomonadales (n=4,572) at 44.7%. Several orders with real sample size sit at a clean 0%: Flavobacteriales (n=35), Vicinamibacterales (n=111, the single largest order checked with zero multicopy genomes), Xenobiales (n=46), Methylomirabilales (n=17). A handful sit at or near 100% with more than a couple genomes behind them: Chloracidobacteriales (100%, n=10), Bradymonadales (92.6%, n=27), Rubrobacterales and SAR324's own order (each 85.7%, n=7). Read the very small-n leaves (many of the 100% entries are n=1) as noise, not signal — but the large-n contrasts (Rhodobacterales vs. Pseudomonadales within the same phylum and class; Vicinamibacterales' flat zero against a n=111 sample) are real enough to trust, and are exactly the kind of resolution the phylum-only ring above averages away.

**Promiscuous-cluster deep dives** (`figures/promiscuous_cluster_*_radial.png`) — **the cluster that was the #1 pick after the first audit, `...246448549` (REDSEA-S09-B13-dominated, 110 genomes/43 genera/9 phyla), has now disappeared completely — zero genomes left.** Its entire "most taxonomically promiscuous" status, it turns out, was itself driven by targets recruited from among the 152 newly-excluded references — the same failure mode that hit the two *original* pre-audit picks (`...131018176`, `...095227834`) at the first correction. Three rounds of "most promiscuous cluster" picks, three rounds of turning out to be substantially or entirely a reference-quality artifact. Re-derived fresh again: the current top-2 are `...117564048` (713 genomes, 28 genera, 8 phyla, archaea-dominated, Nitrosopumilus-heavy) and `...022439766` (380 genomes, 27 genera, 8 phyla, also archaea-dominated, Nitrosopelagicus-heavy) — notably, `...022439766` is the one cluster that has now survived *both* rounds of correction, for whatever that consistency is worth; its genome/genera counts still shifted (230→380 genomes) but it kept its rank. Both current picks are archaea-dominated, a change from the first-audit pair's Pseudomonadota dominance.

### 5.2 Geography

**Global prevalence heatmap** (`figures/phac_pct_global_heatmap.png`) — % of genomes carrying phaC, gridded at 2°×2° over every location OMDB screened. 254,872 genomes with usable coordinates, **10.7% phaC-positive overall (down from 23.7%)** — a direct reflection of §2's genome-count drop. The number of grid cells shown, 815 (≥15 genomes/≥1 sample completeness filter), is unchanged from before the fix — that filter is about total sampling density at a location, not phaC prevalence, so it does not move with this correction.

**Regional specialists** (`figures/phaC_regional_specialists.png`) — clusters geographically concentrated in one place (`geo_mean_resultant_length > 0.85`) rather than cosmopolitan. The first two audit passes only ever re-checked survivors of the prior hand-picked list, which is why the finding looked like it had collapsed to 2 clusters. **A genuine fresh scan of the corrected `phaC_cluster0.7_cluster_ecology.tsv` against the same criteria (also requiring ≥8 genomes with resolved depth) found 55 qualifying clusters** — the finding holds, it just needed re-deriving from scratch rather than from an already-shrunk candidate list. 16 of the 55 are shown here, picked for global and taxonomic spread (5 phyla, not just Pseudomonadota) rather than top-N by genome count: `IMCC9063` (Baltic Sea, largest at n=152), `Sulfitobacter` and `Hyphomonas` (two independent high-Arctic picks at distinct longitudes, ~84°N Svalbard side and ~83°N Siberian side), `UBA10347` (Norwegian Sea, Actinomycetota), `CALLCD01` (Sydney, Australia), `JACZTE01` (tropical W. Pacific/Mariana region, Chloroflexota), `Henriciella` (Adriatic/N. Mediterranean), `Robiginitomaculum_A` (mid N. Atlantic), `Algiphilus` (Southern Ocean, south of Australia), `Nitrosotenuis` (equatorial Atlantic, archaeal), `Ferroglobus` (near New Zealand, archaeal, the deepest by far at ~1,524m average depth), `Tectiglobus` (E. Mediterranean/Aegean), `Janibacter` (South China Sea, Actinomycetota), `CAIYZJ01` (South Atlantic), `JAVJON01` (South Pacific), and `Qipengyuania_C` (true Southern Ocean, ~66°S). Position is each cluster's proper circular-mean centroid, not a naive lat/lon average — averaging longitude naively produced >5,000km position errors for a few of these candidates by crossing the antimeridian.

**Global clusters, re-picked again** (`figures/phaC_marinobacter_global.png`, `phaC_sulfitobacter_global.png`, `figures/phaC_pseudomonas_e_global.png`) — re-scanned the same three genera (≥30 genomes/cluster, geographic concentration R<0.4, max pairwise spread >10,000km) against the corrected `phaC_cluster0.7_cluster_ecology.tsv`:

| Genus | Qualifying global clusters | Total genomes | Change from first-audit pass |
|---|---|---|---|
| Marinobacter | 6 | 952 | was 9 clusters / 1,587 genomes |
| Sulfitobacter | 3 | 972 | was 6 clusters / 2,931 genomes |
| Pseudomonas_E | 2 | 807 | was 9 clusters / 2,034 genomes |

All three genera lost roughly half their qualifying clusters and genomes, in proportion with the overall phaC-count drop — no genus was disproportionately hit, unlike the regional-specialist and promiscuous-cluster picks above. **Sulfitobacter remains the headline pick** (still the largest total, if now only narrowly ahead of Marinobacter) — overlay rebuilt at `figures/phaC_sulfitobacter_overlay.png`, now showing its 3 clusters with >200 genomes (of 23 total, down from 6 of 39). All three still visibly span every major ocean basin with real overlap, the same "shares a range" story as before, just with less absolute data behind it. (Fixed a real, pre-existing bug while rebuilding this: the genus-name-to-filename logic stripped underscores, silently turning `Pseudomonas_E`'s output into a nonsense-named `phaC_pseudomonase_global.png` instead of updating the file this document actually references — corrected in both `plot_genus_global_clusters.py` and `plot_genus_global_overlay.py`.)

### 5.3 Habitat

**Prevalence by ocean habitat** (`figures/phac_pct_by_ocean_habitat.png`) — % phaC-positive per habitat category (≥200 genomes each). **27,769/257,321 genomes phaC-positive overall (10.8%, down from 23.8%).** The same habitats lead, and by similar or larger margins: whale-fall bone biofilm (68.5%), hydrozoa tissue (37.6%), algae tissue (34.0%), estuarine sediment (33.2%), coral tissue (26.4%), sea ice (25.1%), biofilm (24.6%) — all still well above the open-water baseline (9.3%). Sponge tissue is now 22.1% (was 38.2%) — still clearly enriched over baseline, but the specific number moved more than most, consistent with sponge-tissue genomes having disproportionately relied on some of the now-excluded weak references (see §3's tier-level sponge discussion, which shows this even more starkly).

#### 5.3.1 Does the habitat effect survive controlling for phylum?

Same method as before (`figures/scripts/phac_habitat_phylum_controlled_test.py`): Cochran-Mantel-Haenszel test stratified by GTDB phylum, plus a phylum-composition-standardized expected rate. **The enrichment not only survives this second correction, it comes out stronger for the top habitats.** Full results, all 15 tested habitats, in `figures/phac_habitat_phylum_enrichment_test.tsv`:

| Habitat | n | Raw % | Composition-only expected % | CMH odds ratio | CMH p |
|---|---|---|---|---|---|
| Animal bone biofilm | 298 | 68.5% | 22.5% | 8.61 | 7.8×10⁻⁸⁵ |
| Marine Hydrozoa tissue | 1,171 | 37.6% | 15.8% | 4.68 | 5.7×10⁻¹¹⁷ |
| Marine algae thallus | 747 | 34.0% | 12.8% | 5.21 | 2.4×10⁻⁷⁸ |
| Estuarine sediment | 572 | 33.2% | 16.0% | 3.15 | 1.7×10⁻³² |
| Coral tissue | 901 | 26.4% | 12.4% | 3.67 | 9.0×10⁻⁵² |
| Sea ice | 760 | 25.1% | 14.8% | 2.26 | 5.0×10⁻¹⁹ |
| Marine biofilm | 4,000 | 24.6% | 12.9% | 2.89 | 1.0×10⁻¹⁴¹ |
| Marine Porifera tissue | 11,849 | 22.1% | 8.5% | 3.60 | <10⁻³⁰⁰ |
| Marine sediment | 11,424 | 16.1% | 11.0% | 1.92 | 2.9×10⁻¹⁰⁴ |
| Brackish sea water | 4,949 | 11.9% | 9.5% | 1.60 | 1.8×10⁻²⁰ |
| Estuarine water | 1,082 | 10.2% | 14.3% | 0.77 | 0.013 |
| Open water (seawater) | 211,369 | 9.3% | 22.2% | 0.35 | <10⁻³⁰⁰ |
| Hydrothermal vent sediment | 2,066 | 5.3% | 9.4% | 0.62 | 2.4×10⁻⁶ |
| Cold seep sediment | 2,451 | 4.6% | 7.1% | 0.75 | 0.006 |
| Hydrothermal vent fluid/plume | 3,075 | 4.1% | 9.8% | 0.39 | 7.1×10⁻²² |

Reading this against the first-audit table: the top habitats' CMH odds ratios *increased* (whale-fall bone biofilm 6.04→8.61, hydrozoa 3.08→4.68, algae thallus 4.38→5.21, coral 3.39→3.67, sponge 2.58→3.60) even as the raw percentages and composition-only baselines dropped in step with the overall phaC rate. That is the signature of the excluded references having been diluting a real signal, not manufacturing one — removing weak, low-confidence hits from a habitat's own denominator sharpened the contrast between it and the (also-cleaned) dataset background rather than erasing it. The two hydrothermal-vent categories again come out as the "large-n, not large-effect" case (CMH OR 0.62 and 0.39, both below 1 despite p≪0.001 raw) — unchanged in character from the first pass, and seawater remains the depleted default bucket (CMH OR 0.35).

### 5.4 Depth

**Rebuild note:** the underlying all-vs-all self-search (`catalytic_domain/selfsearch/hits.tsv`, phaC-vs-phaC, distinct from §4's phaC-vs-reference search) is reused rather than re-run, but `figures/scripts/build_selfsearch_derived_tables.py` had the same staleness bug just fixed elsewhere in this pass: it was reading `/tmp/verified_phac_genome_targets.pkl` directly without re-filtering against the current bad-query list, and it was not dropping self-search hits where either side was a now-excluded target. Both fixed; every table below is rebuilt from the corrected version.

**Single-organism depth/cluster case studies** — REDSEA-S09-B13, the genus this line of inquiry started from ("Vibrio C8YNX0 is at all depths"), lost nearly all its evidentiary basis in the fix: only 6 genomes with resolved depth remain, across 2 clusters confined to a narrow 270-480m band, nowhere near the old 0-5,100m range the original "same cluster persists from surface to deep" finding relied on. That finding is retired, not restated here as still true, and the multi-genus comparison chart built around it (`figures/three_genera_depth_clusters.png`) is retired along with it — two of its three genera collapsed post-fix, and it's dropped in favor of the single-organism chart style below.

**Vibrio** (`figures/vibrio_depth_clusters.png`) — still holds: 53 genomes with resolved depth, 2 clusters. The dominant cluster (`...132148266`, 51 genomes) spans the full 0-4,000m range on its own, the same "one cluster, all depths" pattern the original finding was about, just now resting on a smaller, cleaner base.

**Sulfitobacter** (`figures/sulfitobacter_depth_clusters.png`) — new addition, picked for the same reason it's also this section's headline "genuinely global cluster" pick (§5.2 above): 236 phaC-positive genomes with resolved depth, 17 distinct clusters, the best combination of genome count, cluster diversity, and depth range of any genus checked. Several clusters independently span most of the observed depth range on their own — `...0126950826` (0-3,000m), `...0018755333` (0-2,820m), `...0045457530` (0-4,000m, the full range) — while several others stay confined to a narrow near-surface band, the same contrast (some clusters depth-restricted, some not) as Vibrio's 2-cluster picture, just with far more clusters to see it across.

**Hadal trench depths** (`figures/hadal_cluster_depth_span.png`, `hadal_genera_depth_clusters.png`) — **16 verified genomes** now reach hadal depth (>6,000m), down from 29 — falling in step with the overall genome-count drop, not disproportionately. These fall into **7 distinct 70%-identity clusters** (down from 15). Genus/cluster correspondence has not been individually re-examined at this scale (n=16 is now small enough that this is closer to "here are the remaining cases" than "here is a population pattern," the same caveat as §3's tiny tiers) — read the regenerated figures directly rather than relying on the old genus list, which is now stale (it named 10 genera including some that may no longer have any hadal representative left).

**Genomes whose synthase is highly divergent from the rest of the database** (`figures/phac_divergent35_vs_depth.png`) — same self-search, restricted to candidates whose best non-self hit is <35% identity anywhere in the corrected dataset. **Collapsed from 284 genome-level candidates to 24** (16 distinct target_ids, still forming 16 singleton clusters — 100% singleton rate, unchanged in character). This is a real, mechanistically-understood shift, not just "fewer genomes so fewer candidates": with the contaminated/weak targets removed from the comparison pool entirely, many candidates that used to look "divergent" (because their best available match happened to be a weak, spurious partial hit) now find a legitimately close relative among the remaining clean candidates instead, and drop out of the <35%-identity bucket. Much of what looked like independently-divergent phaC before this fix was, at least in part, an artifact of what it was being compared against, not a real property of those sequences. The 16 that remain span 6 phyla (down from 31) — still genuinely spread across distinct lineages, just a much smaller, more conservative set of genuinely-divergent cases.

### 5.5 Temperature

**WOA23 annual temperature** (`figures/phaC_woa_temperature_depth.png`) — genomes joined to NOAA WOA23 1°-grid annual climatological temperature at their sample depth. 10,737 of 10,762 attempted joins matched (25 unmatched). 1,064 of 10,595 plotted rows (10.0%, essentially unchanged from the pre-fix 10.1%) come from sub-zero-annual-temperature water — the *rate* held steady even though the absolute numbers dropped by more than half, consistent with sub-zero-water sampling not being disproportionately affected by the excluded references.

**TemStaPro stability vs. ocean temperature** (`figures/phaC_temstapro_vs_ocean_temperature.png`) — per-sequence thermostability predictions (predictions themselves are unchanged, being a function of sequence alone; only the metadata join and which points get plotted changed here) against each genome's local ocean temperature. 4,225 rows plotted after QC (94,211 removed) — both numbers moved a lot from the pre-fix 12,150/45,154, since TemStaPro was originally run on a much broader sequence pool than the now much-smaller verified-phaC/depth-resolved subset this figure plots. **Restyled 2026-10-02, opacity only, per direct feedback it was hard to see**: the dominant `<40` mesophilic class (3,827 of 4,224 points) was plotted at alpha 0.18, which at that density read as barely-visible gray haze rather than a dense band; bumped to 0.55 (mesophilic) and 0.80 (every other class, up from 0.50). No data or finding change.

**Added 2026-10-02, salinity and dissolved O2 (`figures/scripts/map_phac_genomes_to_woa_salinity_oxygen.py`, `figures/scripts/plot_phac_woa_salinity_oxygen.py`, `figures/phac_woa_salinity_oxygen.png`).** Same WOA23 1°-grid join as the temperature figure above, extended to the other two variables NOAA distributes at this resolution — salinity (PSU) from the `decav` multi-decade product, dissolved O2 (μmol/kg) from the `all` product (oxygen has less historical data than temperature/salinity, so WOA uses the full record rather than a decade-averaged one for it — confirmed live against the NCEI server, the `decav` oxygen path 404s, `all` is the real one). **What WOA23 actually gives per cell, directly answering the "is this one point or a range" question: a single objectively-analyzed climatological mean per 1°-grid-cell/standard-depth, not a raw in-situ reading and not a min/max range.** A companion standard-deviation product (`sd` in place of `an` in the filename) exists for every WOA23 variable if a breadth/spread proxy is ever wanted instead — not fetched here since the direct ask was for the mean values themselves.

**Population, stated plainly since it is a real ceiling, not a choice:** of the 31,443 QC-passing phaC-positive genomes (self-computed directly from `genome_family_matrix.tsv`/`_phac_qc.load_bad_targets()`, 21 off the canonical 31,464 in §2 from a small file-vintage skew between the depth-enriched metadata file and the default QC source — immaterial at this scale), only 10,758 (34.2%) have lat/lon/depth populated at all, the same sparse-depth-coverage ceiling §5.5's temperature figure and §7's rarefaction-by-depth panel already found. 10,734 of those matched both salinity and oxygen. The resulting scatter (colored by dominant habitat) shows the expected funnel shape — most points cluster at full-ocean salinity (33–36 PSU) spanning nearly the whole oxygen range (0–400 μmol/kg), plus a smaller brackish/estuarine tail (6–25 PSU) that stays comparatively oxygen-rich. 481/10,734 (4.5%) fall in hypoxic water (<63 μmol/kg, the standard ~2 mg/L marine-hypoxia cutoff) — consistent with the OMZ-associated sampling already surfaced elsewhere in this project (§12.6's Scalindua/Pseudothioglobus finding, both Eastern Tropical Pacific OMZ genomes).

**Single-variable range panels, for use beside the TemStaPro figure** (`figures/phac_woa_salinity_panelB.png`, `figures/phac_woa_oxygen_panelC.png`; `figures/scripts/plot_phac_woa_salinity_oxygen_panels.py`) — the same 10,734 genomes, one horizontal range per variable (full range, middle 50%, median) in the TemStaPro figure's palette. Salinity: 6.7-40.6 PSU, middle 50% 34.2-35.6, median 34.9. Dissolved O2: 3-414 μmol/kg, middle 50% 198-258, median 221, with the hypoxia threshold marked (4.5% of genomes below).

**Files:** `figures/scripts/map_phac_genomes_to_woa_salinity_oxygen.py`, `PHA_bioprospecting/omdb_search/results/phaC_genomes_woa23_salinity_oxygen.tsv`; `figures/scripts/plot_phac_woa_salinity_oxygen.py`, `figures/phac_woa_salinity_oxygen.png`/`.pdf`; `figures/scripts/plot_phac_woa_salinity_oxygen_panels.py`, `figures/phac_woa_salinity_panelB.png`/`.pdf`, `figures/phac_woa_oxygen_panelC.png`/`.pdf`.

### 5.6 The whole cluster landscape, in one figure (`figures/phac_cluster_landscape.png`)

A capstone overview tying §5.1's regional specialists and §5.2's Sulfitobacter finding together in one picture, rather than as two separate hand-picked case studies: one point per phaC_cluster0.7 (70%-identity) cluster, x = genomes carrying it (recurrence, log scale), y = distinct sampling locations carrying it (geographic recurrence), color = number of distinct GTDB classes the cluster's genomes span. Phylum was tried first and confirmed nearly useless as a color channel — 97.6% of clusters sit in exactly one phylum — one level down (class) still shows real variation (95.8% single-class, but 148/20/8 clusters span 2/3/4+ classes), so that is what is plotted, as a 4-bucket categorical scale rather than continuous (continuous would waste almost its whole range on the uninformative single-class majority).

**"Location" is a rounded (lat, lon) pair, not a sample_id or study_id — checked directly rather than assumed, and both alternatives would have been wrong in different directions.** `sample_id` over-counts: 1,154 of 3,086 distinct locations in this dataset have more than one `sample_id` at the identical coordinate (repeat visits, multiple depths or size-fractions drawn at the same station). `study_id` distorts in both directions at once — one study (TARA Oceans) spans many locations, while conversely several independent studies can concentrate on one small region (UBA10347 below is exactly that case: 14 studies, but still geographically concentrated per its own `geo_mean_resultant_length`) — so counting studies would have overstated IMCC9063's geographic reach (11 studies) as much as it understated its true sampling density (31 distinct nearby stations, all within the Baltic).

Membership and counts are recomputed fresh from the raw cluster/genome/metadata joins with current QC applied — including §9.12's 19 newly-excluded no_hmm_triad_support targets — not read from the older `phaC_cluster0.7_cluster_ecology.tsv` summary (which predates that exclusion and in any case only ever recorded each cluster's top-5 genera/phyla/studies, not true distinct counts). **4,340 clusters** with at least one QC-passing genome.

**A real pattern falls out of just looking at the whole landscape at once that neither case study alone made obvious: taxonomic breadth tracks recurrence.** The colored (multi-class) points are not scattered randomly — they concentrate toward the upper-right (high genome count, high location count) while the lower-left mass (rare, narrowly-sampled clusters) is almost uniformly single-class grey. Clusters that turn up in many genomes across many distinct locations are disproportionately also the ones that have spread across multiple taxonomic classes — consistent with either horizontal transfer or a broadly-conserved ancestral gene spreading with its host lineages, versus rare/narrow clusters staying taxonomically confined by construction (not enough independent samples to show spread even if it exists).

**The two named groups sit at opposite ends of this landscape, exactly as their names suggest, with one real nuance.** The 16 regional-specialist clusters (§5.1) sit in the lower-left-to-middle: low-to-moderate genome counts (2-140), 2-31 distinct locations — the nuance is that "regional specialist" does not mean "one sampling event": IMCC9063 (106 genomes) spans 31 distinct nearby stations, all still confined to the Baltic Sea per its geographic-concentration score, so these clusters are geographically concentrated, not necessarily undersampled. The 3 Sulfitobacter clusters (§5.2) sit isolated in the upper-right corner: 143-334 genomes, 87-167 distinct locations each — genuinely the most-recurrent, most-geographically-dispersed clusters in the entire dataset, not merely "large." One of the three (`...126950826`) has fallen to 143 genomes under the current, more complete QC — below the >200 threshold that originally qualified it — a small further data-quality correction, not a reversal of the finding (87 distinct locations alone still puts it far outside the rest of the distribution). (A dashed-box highlight around both groups was tried and dropped: it necessarily also enclosed unrelated clusters sharing similar coordinates, and implied "single-location" for the regional specialists in a way that isn't true for several of them — the two groups are identified in `figures/phac_cluster_landscape.tsv` for anyone who wants to look them up directly instead.)

**Files:** `figures/scripts/plot_phac_cluster_landscape.py`; `figures/phac_cluster_landscape.png`/`.pdf`, `figures/phac_cluster_landscape.tsv` (4,340 clusters, one row each).

## 6. Structure prediction: resolving the tiers with no direct sequence evidence

**STALE — deferred as of the 2026-09-22 phaC fix, not yet rebuilt.** Everything below describes the pipeline as it existed before that fix and should not be trusted at face value. Two concrete problems, both already identified: (1) the whole premise — resolving the "no direct evidence" tiers — has mostly evaporated, since §3's rebuild shows those tiers now hold 27 genomes total (0.09% of the dataset), not the 52.5%/~35,900 genomes this pipeline was sized for; (2) the audited reference set used both for §4's sequence comparison and as this section's own ESMFold/Foldseek reference structures contains all 152 now-excluded accessions (confirmed by direct header comparison — see §4), so even the parts of this pipeline that are not about the unresolved tiers (the reference-structure fold set) are built on contaminated input. §4 and §7-10 have all been rebuilt against the corrected data in this pass; this section has not, by explicit decision — the scope of what it would even need to do changed too much to rebuild opportunistically alongside everything else. Left in place below as a historical record of the approach, not as current guidance. Rebuilding this properly (if still wanted, given how few genomes now need it) is its own next task: a much smaller "resolve the remaining 27 genomes" job, not the original ~7,300-structure undertaking.

§3 established five evidence tiers for phaC. **(Numbers below are pre-fix and superseded — see §3 for current figures.)** Two are already confident (catalytic triad complete, 42.0%; HMM-supported, 5.5%) — direct protein-level evidence, no further work needed. The other three (≥5 other genes 6.8%, 1-4 other genes 43.9%, phaC only 1.8% — 52.5% of the whole verified dataset) have no direct evidence either way: real pathway context in the first two, nothing at all in the third. Sequence-only methods (HMM, mmseqs homology, catalytic-triad projection) have been run against these already (§3-4) and can't resolve them further — the next available independent check is structure: does the *folded* protein look like a real PhaC catalytic domain, regardless of what its sequence identity says.

### 6.1 Scale and approach

Folding all 68,424 verified genomes individually would mean predicting ~48,000 structures for the three unresolved tiers alone — a real undertaking even on a GPU cluster. Deduping to one representative sequence per phaC_cluster0.7 cluster (70%-identity groups) cuts this to a much more tractable **4,992 sequences** (one per cluster touched by an unresolved-tier genome, length-filtered to 150-700aa to exclude obvious fragments) — clusters, not genomes, are the natural unit here anyway, since near-identical sequences within a cluster would fold near-identically. Combined with a **428-sequence positive-control sample** (stratified by phylum, drawn from clusters touched only by triad-complete/HMM-supported genomes — confirms the whole ESMFold→Foldseek approach actually recovers the right answer on cases already known to be real, before trusting it on the uncertain ones) and the **1,875-sequence audited reference set** (§1.4/§4 — these get folded too, to serve as the Foldseek comparison targets, built from the same verified pool as everything else in this project rather than an arbitrary external structure database), the total scope is **~7,300 structures**. That's a reasonable scale for ESMFold on a single GPU node — not an AlphaFold2/ColabFold-scale undertaking, which is exactly why ESMFold (a single forward pass, no MSA search, seconds-to-low-minutes per structure) is the right first tool rather than starting with the slower, MSA-dependent alternatives.

### 6.2 Pipeline

- `structure_prediction/build_fold_inputs.py` — builds the three FASTA sets described above from the same verified-tier data as §3 (`/tmp/phac_verified_triad_hmm_group.pkl`, `/tmp/verified_phac_genome_targets.pkl`) plus the cluster assignment table. Deterministic (fixed random seed) so the positive-control sample is reproducible.
- `structure_prediction/run_esmfold.py` — the folding driver. Uses HuggingFace `transformers`' `EsmForProteinFolding` rather than Meta's original `fair-esm[esmfold]` package deliberately: the original needs `openfold`'s custom CUDA attention kernels compiled against the exact local CUDA/PyTorch build, a common source of cluster-install pain; the `transformers` port reimplements the same model in plain PyTorch with no custom kernel step. Writes one PDB file per sequence plus a summary TSV (length, mean pLDDT, pTM, status). Resumable — skips any target_id whose PDB already exists, so a retried/re-submitted array task only fills gaps.
- `cluster/install_esmfold.sh` — environment setup. Adds ESMFold's packages (torch, transformers, accelerate, einops) to the *existing* `pha-reference` env (the one `source cluster/env_activate.sh` activates) rather than creating a separate one — only 4 new packages, not enough to justify a second env and a second activation step in the normal workflow. Every installed file is placed via `pip install --target=` onto scratch (`/scratch/morrill/users/hmp278/esmfold_packages`, not the env's own site-packages under `$HOME`) and imported into the existing env via a generated `cluster/esmfold_pythonpath.sh`. Model-weight cache (`$HF_HOME`, ~2.7GB) and the pip download cache also default to that same scratch path.
- `cluster/run_esmfold.sbatch` — SLURM array job, one task per batch slice of one input FASTA; run once per input file (uncertain / positive-control / reference). Sources `cluster/env_activate.sh` + the generated `esmfold_pythonpath.sh`.

**Two real install bugs found and fixed live** (worth knowing before the same class of issue reappears with ColabFold below): (1) `pip install --target` *silently skips* any file that already exists unless `--upgrade` is passed — a second install attempt left a broken mix of old and new package files; `install_esmfold.sh` now wipes the target directory clean before every run. (2) An unpinned `transformers>=4.35` resolved to `5.17.0` — a major version with breaking API changes relative to the `4.x` line this pipeline was written against — which failed importing ESMFold with a `torch.distributed.fsdp` `ImportError`; pinned to `transformers==4.44.2`. Also dropped a stale hardcoded `--index-url .../cu121` for PyTorch — a plain `pip install torch` on this cluster already resolves a CUDA-enabled build with its own bundled runtime.

**GPU nodes have no internet:** `install_esmfold.sh` now actually downloads the ~2.7GB `facebook/esmfold_v1` weight checkpoint on the login node (into `$HF_HOME` on scratch) as part of the install itself, rather than leaving that as a follow-up suggestion — the weights need to already be cached before a GPU job can use them. `run_esmfold.sbatch` sets `HF_HUB_OFFLINE=1`, so if that caching step ever got skipped, the job fails immediately with a clear "not in cache" error instead of hanging while trying to reach `huggingface.co` from a node that can't.

### 6.3 Foldseek and ColabFold: installed, not yet run

- `cluster/install_foldseek.sh` — static binary install, same distribution model as `cluster/install_mmseqs2.sh` (same lab, same prebuilt-GitHub-release-tarball approach) — no conda env, no Python, nothing to pip-install. Installs to `cluster/bin/foldseek`.
- `structure_prediction/run_foldseek_search.sh` — builds a Foldseek database from the folded reference structures, then searches the uncertain-tier and positive-control structures against it (`easy-search`, TM-align mode for a direct TM-score). Deliberately loose (`-e 10`, `--max-seqs 2000`) rather than Foldseek's tighter default: at this stage we specifically want every candidate's best hit reported even if weak, not silently dropped from the output for scoring below a threshold — dropping weak hits would bias the "where should the cutoff go" distributions in §6.3.5 toward looking better than reality. Needs real `.pdb` output from the ESMFold jobs first; not runnable yet.
- `structure_prediction/build_structural_evidence_table.py` — collapses that raw, multiple-hits-per-query Foldseek output into one best-hit row per candidate (ranked by highest `alntmscore`, ties broken by bits), with columns `candidate_id, group, status, best_reference, qtmscore, ttmscore, alntmscore, aligned_length, qcov_struct, tcov_struct, structural_pident, evalue, bits, prob`. Cross-checks against `fold_manifest.tsv` (the full candidate list) so candidates with **no** hit at all — even at the loose `-e 10` above — still get an explicit `status=no_hit` row instead of silently vanishing from downstream counts. Dry-run tested against synthetic data end-to-end (real `.pdb`s don't exist yet) to confirm the best-hit selection and no-hit accounting both work correctly.
- `figures/scripts/plot_structural_evidence_violins.py` — six-panel violin comparison (qtmscore, ttmscore, alntmscore, structural %identity, query/target structural coverage), positive controls vs. uncertain tier, styled like §4's sequence-evidence violins. Reports each group's no-hit count in the subtitle rather than only plotting the candidates that got a hit. No cutoff line is drawn — see §6.3.5.
- `cluster/install_colabfold.sh` — a **dedicated** conda env on scratch (`/scratch/morrill/users/hmp278/conda_envs/colabfold`), deliberately *not* added to the shared `pha-reference` env the way ESMFold was: ColabFold pulls in JAX plus a pinned AlphaFold fork (haiku, dm-tree, a jax/jaxlib build tied to the local CUDA version) — a much larger, more version-sensitive dependency tree, and a poor fit for an env other work depends on. Uses this project's existing miniforge3 install, just a new env prefix under it. ColabFold over raw AlphaFold2 specifically because AlphaFold2's own database-search path needs ~2.2TB of downloaded genetic databases — disproportionate to this project's actual need (a few hundred to a few thousand "hard" cases). ColabFold's MSA generation defaults to a free remote API (api.colabfold.com) instead, so no local sequence database download is needed for a first pass; structure inference still runs locally on GPU.
- `cluster/run_colabfold.sbatch` — job template for later use on the *escalation subset only* (candidates ESMFold handled poorly or Foldseek left ambiguous), not the full ~7,300-sequence set — that scale distinction is the whole reason for doing the cheap ESMFold pass first.

**Same honest caveat as ESMFold:** none of the Foldseek/ColabFold scripts have been run live yet either. JAX's CUDA-version sensitivity is a well-known common source of ColabFold install friction specifically (not just this project's own uncertainty) — expect at least one more round of pasting an error back, the same way ESMFold needed two.

### 6.3.5 Rescue cutoff: not chosen yet, on purpose

The point of this whole structural check is to answer "does the fold look like a real PhaC," and the honest way to answer that is to look at where positive controls and uncertain candidates actually land on `qtmscore`/`ttmscore`/`alntmscore`/structural %identity *before* picking a threshold — not decide a round-number cutoff (e.g. "TM-score > 0.5") in advance and hope the data cooperates. `plot_structural_evidence_violins.py` exists to make that comparison directly. Read for: (a) do positive controls cluster tightly high, confirming the pipeline itself works; (b) does the uncertain tier show a bimodal split (some candidates as confident as the positive controls, others much lower) rather than a smooth continuum — a visible split point is a far more defensible cutoff than an arbitrary one; (c) what fraction of each group got **no hit at all** even at the loose `-e 10` search threshold, since that's itself part of the answer (a candidate with zero structural hit against 1,875 references is a very different case from one that hit something with a mediocre score).

### 6.4 Next steps

1. `source cluster/env_activate.sh` then run `cluster/install_esmfold.sh` once, then submit `cluster/run_esmfold.sbatch` three times (once per input FASTA). **In progress as of this writing** — ESMFold jobs are running on the cluster.
2. Run `cluster/install_foldseek.sh` and `cluster/install_colabfold.sh` (independent of step 1, can happen in parallel) so both are ready the moment they're needed.
3. Once ESMFold structures land: run `structure_prediction/run_foldseek_search.sh`, then `structure_prediction/build_structural_evidence_table.py`, then `figures/scripts/plot_structural_evidence_violins.py` — this is the actual "does it look like a real PhaC" test (structural alignment, not sequence), collapsed to one best-hit-per-candidate table and viewed as distributions before any cutoff is picked (§6.3.5).
4. Positive controls should score well against the reference Foldseek DB if the pipeline is working; if the uncertain tiers score comparably, that's real structural evidence for divergent-but-genuine phaC (a third, independent line of evidence beyond §3's HMM/triad and §4's sequence homology). If they score poorly despite the positive controls succeeding, that's real evidence some of the "1-4 other genes"/"≥5 other genes" tier is not phaC after all.
5. For any candidates ESMFold handled poorly (very low pLDDT) or where the Foldseek verdict is ambiguous, build a small escalation FASTA from just those and run `cluster/run_colabfold.sbatch` on it.

**Files:** `structure_prediction/build_fold_inputs.py`, `run_esmfold.py`, `run_foldseek_search.sh`, `build_structural_evidence_table.py`, `uncertain_cluster_representatives.faa` (4,992), `positive_control_representatives.faa` (428), `audited_reference_set.faa` (1,875), `fold_manifest.tsv`; `cluster/install_esmfold.sh`, `run_esmfold.sbatch`, `install_foldseek.sh`, `install_colabfold.sh`, `run_colabfold.sbatch`; `figures/scripts/plot_structural_evidence_violins.py`.

## 7. How complete is this atlas? Rank-abundance and sampling-effort

Everything above characterizes the phaC genes actually recovered. A separate, equally important question for framing this work honestly to reviewers: how much of the real diversity out there does this dataset actually represent? `figures/scripts/plot_phac_rank_abundance_rarefaction.py` answers this the way a community ecologist would — treating each phaC_cluster0.7 cluster (70%-identity group) as a "species" and each genome carrying it as an "individual" — with a rank-abundance curve and three discovery/rarefaction curves (`figures/phac_rank_abundance_rarefaction.png`).

**Rebuilt 2026-09-22 with two real bugs fixed, not just corrected data.** Built directly from the raw mmseqs2 cluster membership file (`phaC_cluster0.7_cluster.tsv`) joined to the `target_id → genome` table. Found while rebuilding §10 that this script had never actually applied *any* reference-query exclusion (not even the original 67-accession one) — it read the raw join files with no `_phac_qc` filtering at all — and separately that its `target_id → genome` join was a plain Python dict, which silently keeps only the last genome for any target_id shared by more than one (confirmed this is real, not theoretical: 28,694 of 128,199 raw target_ids are NR100 100%-identity representatives shared across multiple genomes). Both fixed: proper bad-target filtering throughout, and a one-to-many `target_id → set(genome)` mapping. (This resolves the open item previously tracked as section 11 of this document.)

Cluster "abundance" = distinct genomes carrying that cluster, not raw protein-hit count, so a genome with two phaC paralogs in the same cluster counts once. Genome universe here (38,762) is *larger* than the 31,464 most of this document uses, and this is the correct pool: it comes from the uncapped protein-to-genome membership list, while `genome_family_matrix.tsv` is built from a join that keeps at most 5 genomes per identical protein (§2). The 18 genomes separating it from §2's 38,744 are a small file-vintage skew, not a methodological difference.

**Panel A — rank-abundance.** 4,349 clusters, 38,762 distinct phaC-positive genomes. Still a long-tail shape: the largest cluster has 1,201 genomes, and 1,754/4,349 clusters (40.3%) are singletons.

**Panel B — genome-order vs. study-block-order discovery.** 5 of 188 studies alone supply 38.0% of all phaC-cluster genomes. Both genome-order and study-block-order curves are still climbing with no sign of flattening at the full ~38,700-genome extent of the data, meeting at the same final cluster count as they mathematically should. Neither framing shows saturation — unchanged in character from before this fix, despite the smaller, now-bug-free genome universe.

**Panel C — well-sampled vs. rare/host-associated habitats.** "Well-sampled" = Seawater, Marine sediment, Sponge tissue (30,499 phaC-positive genomes here), "rare/host-associated/extreme" = the other 12 §5.3 habitats (3,869 genomes). **The rare/host-associated curve still overtakes the well-sampled curve**, around the same ~2,000-3,000-genome mark as before — the headline finding survives this fix intact: genomes from smaller, less-sampled habitats turn up new clusters at a higher per-genome rate than the well-sampled background, despite roughly 8× fewer genomes to draw from in total.

**Panel D — shallow vs. deep (secondary, lower confidence).** Real depth data exists for 11,993/38,762 genomes (30.9%, similar coverage rate to before). Still no dedicated hadal bucket. Shallow (0-200m, n=9,569) vs. deep (200m→4000m, n=2,424) curves still track closely with no dramatic separation — same "we cannot yet tell" read as before, not "no effect."

**Overall framing for reviewers, unchanged by this fix:** none of the four panels show saturation, and Panel C's finding — that unusual/host-associated habitats yield new diversity faster per genome sampled than the well-sampled background — survives a from-scratch rebuild with two real bugs fixed. This remains a first atlas, not a complete survey.

**Files:** `figures/scripts/plot_phac_rank_abundance_rarefaction.py`; `figures/phac_rank_abundance_rarefaction.png`/`.pdf`.

**Replaced 2026-09-29 for the habitat-vs-sampling question specifically (Panel C above, which was reported as unintuitive): `figures/scripts/plot_phac_diversity_habitat_landscape.py`** builds one hero figure instead of a four-panel dashboard — a single global rarefaction curve (permutation mean + 95% interval, genomes sampled vs. distinct clusters recovered) with every habitat carrying ≥50 phaC-positive genomes overlaid as one point, colored by whether it is enriched for globally rare clusters (found in ≤5 genomes anywhere in the atlas — defined once, globally, not per habitat) relative to a matched-size random draw. This sharpens Panel C's finding rather than overturning it: **every** habitat sits below the global mixed-community expectation (richness ratio 0.19-0.84; none reaches 1.0) — restricting to any single habitat is always less rich than an equal-size random draw across all habitats combined, an expected signature of real between-habitat turnover (beta diversity), not evidence any habitat is exhausted. The informative signal is the *ranking*: Marine sediment (0.84) and Coral tissue (0.82) track closest to the mixed-community rate; Marine Porifera tissue (0.19) and Estuarine water (0.21) are the most redundant. Rare-cluster enrichment is a separate axis and picks out a different set: Hydrothermal vent sediment, vent fluid/plume, and Coral tissue disproportionately carry clusters found in ≤5 genomes anywhere in the atlas (log2 enrichment +1.8 to +2.4) — a chemosynthetic/extreme-habitat signal the richness ratio alone does not surface. Chao2 asymptotic richness estimate (incidence-based, a single closed-form number, not an extrapolated curve — a full iNEXT-style extrapolation was considered and deliberately not attempted, since this project has no existing implementation to build on and the instruction was not to invent one): **6,762 estimated total clusters vs. 4,345 observed, 64% already sampled** — the one saturation number Panel B's curves don't reduce to on their own. Full per-habitat statistics (expected clusters, permutation confidence intervals, empirical p-values, rare-cluster fractions for all 15 qualifying habitats, not just the labeled subset) are in the companion stats table.

**Files:** `figures/scripts/plot_phac_diversity_habitat_landscape.py`; `figures/phac_diversity_habitat_landscape.png`/`.pdf`, `figures/phac_diversity_habitat_landscape_stats.tsv`.

**Added 2026-09-29, a complementary view at study granularity: `figures/scripts/plot_phac_cluster_bucket_study_heatmap.py`** — a clustered heatmap, one row per study (≥50 phaC-positive genomes; 100 studies clear this bar out of 188 total), one column per cluster-size bucket (1 / 2-5 / 6-20 / 21-100 / >100 genomes, sized **globally** across the whole atlas, not within that study), cell = share of that study's own distinct clusters falling in that bucket. Rows are hierarchically clustered (average-linkage euclidean on the bucket-proportion vectors) to let real groupings emerge rather than imposing one; columns stay in fixed size order since reordering them would destroy the one axis that means something on its own. Two renders, since a handful of multi-ocean-basin studies (TOPC, TPAC, SANC23-1, CAOS20-1, WANG22-1, and 6 others — flagged by longitude span ≥180°, 11/100 studies) are not really comparable to single-site regional studies: one with all 100 studies, one with those 11 excluded (89 remain). Side color strips show each study's dominant habitat and mean |latitude|, to read the "does clustering track habitat/region" question directly off the figure.

**The pattern the dendrogram actually finds, quantified rather than eyeballed:** a small clade of 14 studies breaks off first in both renders (ROTH18-1, SILV23-1, SUTE22-1, TANS21-1, ATLA15-1, CARD22-1, and 8 others) with a bucket profile skewed toward small/rare clusters — mean 52.8% of their distinct clusters are singleton or 2-5-genome (vs. 19.2% for every other study) and only 26.5% are in the 21-100/>100 "cosmopolitan" buckets (vs. 61.2% for the rest). That same clade is **86% non-Seawater** (12/14 studies — sediment, algae thallus, coral tissue, hydrothermal vent, estuarine, freshwater aquaculture), against 31% non-Seawater (27/86) for every other study. Read plainly: studies whose phaC repertoire leans toward globally rare/small clusters are disproportionately non-Seawater; studies dominated by large, cosmopolitan clusters are disproportionately Seawater. Beyond this one clade, the habitat strip does not show clean block structure — Seawater is the dominant habitat for the large majority of studies at this ≥50-genome threshold, which flattens the habitat signal everywhere else in the tree, not just a failure to find one. The |Lat| strip shows no comparably obvious pattern on visual inspection; a real regional/latitudinal test (this project has no ocean-basin classifier to build a stronger one from raw lat/lon) was not attempted beyond that eyeball check.

**Files:** `figures/scripts/plot_phac_cluster_bucket_study_heatmap.py`; `figures/phac_cluster_bucket_study_heatmap_all.png`/`.pdf`, `figures/phac_cluster_bucket_study_heatmap_no_global.png`/`.pdf`, `figures/phac_cluster_bucket_study_stats.tsv`.

**Verdict on the study heatmap, from direct review: not much of a pattern beyond the one clade above** — worth recording plainly rather than over-mining it further. The habitat/region-clustering question this was built to answer came back largely negative once Seawater's dominance is accounted for; not pursued further.

**Added 2026-09-29, a second version of the diversity accumulation landscape (§7 above), swapping habitat aggregation for per-study points: `figures/scripts/plot_phac_diversity_study_landscape.py`.** Same global rarefaction curve, but **183 of the 188 studies with a phaC-positive genome** are plotted individually (not aggregated to 15 habitat points, and not restricted to the heatmap's ≥50-genome floor — a plain scatter has no row-label legibility problem). The 5 excluded studies each have exactly 1 phaC-positive genome — 3 land exactly on (1,1), which visually overlapped into what first read as one confusing point at the origin, 2 more sit at (1,2) — dropped because a single genome cannot really represent a study's own diversity, not because of a plotting limit. Colored by dominant habitat on the same fixed categorical palette/method as the study heatmap (populations still differ slightly between the two figures, so the top-8-habitat ranking is not guaranteed to match exactly). Axis limits are set explicitly flush to the data's own floor rather than matplotlib's default log-scale padding, so the plot origin sits at the corner instead of floating with empty margin around it. Built per direct request as a less confusing alternative to the diverging rare-cluster-enrichment color scheme in the habitat-level version: no permutation-based expected-richness statistics are computed here, this is the observed points only. Visually, the same overall pattern as the habitat-level figure holds at finer grain: every study sits at or below the global curve, and the point cloud is overwhelmingly Seawater-blue with non-Seawater studies scattered through the lower/smaller end, consistent with §7's habitat-level finding that no single study or habitat exceeds mixed-community expectation.

**Files:** `figures/scripts/plot_phac_diversity_study_landscape.py`; `figures/phac_diversity_study_landscape.png`/`.pdf`.

**The same curve with one point per host phylum** (`figures/phac_diversity_phylum_landscape.png`; `figures/scripts/plot_phac_diversity_phylum_landscape.py`) — 35 phyla with at least 2 phaC-positive genomes, x = phaC-positive genomes in the phylum, y = distinct clusters in it, colored by whether the phylum's phaC prevalence is above or below the dataset-wide 11.5%. Every phylum sits below the curve, most far below: Pseudomonadota recovers 88% of the clusters expected for its genome count (it is most of the pool the curve is drawn from, so near-baseline by construction), Planctomycetota 64%, Myxococcota 62%, Desulfobacterota 45%, Actinomycetota 24%, Chloroflexota 13%, Acidobacteriota 7%, Thermoproteota 3%, Desulfobacterota_B 3%, SAR324 2%. Myxococcota and Desulfobacterota are both enriched for phaC and diverse; Thermoproteota and SAR324 are enriched but carry the same handful of clusters repeatedly. Genome counts here follow the uncapped 38,744-genome pool (33,232 Pseudomonadota), not the 31,464 the prevalence figures use — the difference explained in §2.

**Superseded 2026-10-06 for the saturation question** by `figures/phac_accumulation_curves.png` (`figures/scripts/plot_phac_accumulation_curves.py`), which drops the per-phylum points — they answered a different question (which lineages are rich) than the curve does, and were hard to read at a glance — and instead draws the accumulation curve under **two sampling units** on one cumulative-genome axis. *Genome order* draws genomes one at a time at random, the standard curve and the optimistic one: consecutive draws routinely come from the same study, so it inherits within-study redundancy a genuinely new sample would not provide. *Study order* draws whole studies at random, every genome in a study entering at once, treating the study as the unit of independent sampling — genomes within one share a cruise, depth range, protocol and assembly pipeline, so they are not independent draws from the ocean. Both are means of 300 permutations with 95% intervals.

**The two curves differ by about 15% through the middle of the range: at 19,454 genomes, study order has recovered 2,767 clusters against genome order's 3,251.** That gap is how much of the apparent discovery rate comes from pooling studies rather than from phaC diversity itself; study order is the number to quote when the question is how much is left to find. The curves necessarily converge at the full sample, so the gap in between, not the endpoint, is the quantity of interest.

**Chao2 is drawn as a horizontal asymptote with a log-normal 95% interval: 6,762 estimated clusters (95% CI 6,472–7,092) against 4,345 observed, 64% sampled** (Q1 = 1,752 clusters in exactly one genome, Q2 = 635 in exactly two; genome as the incidence unit). The saturation fraction is strongly threshold-dependent, so it is reported at all four identity thresholds this project clustered at rather than at 70% alone:

| Identity | Observed | Chao2 (95% CI) | Sampled |
|---|---:|---|---:|
| 50% | 1,003 | 1,418 (1,313–1,559) | 71% |
| 60% | 2,314 | 3,563 (3,353–3,816) | 65% |
| 70% | 4,345 | 6,762 (6,472–7,092) | 64% |
| 90% | 10,102 | 18,958 (18,303–19,664) | 53% |

Coarse clusters are closer to exhausted than fine ones, as expected — the finer the boundary, the more of the diversity sits in singletons. No threshold is near saturation, and at the finest the atlas has seen about half of what is there.

**Files:** `figures/scripts/plot_phac_accumulation_curves.py`; `figures/phac_accumulation_curves.png`/`.pdf`, `phac_accumulation_curves.tsv` (both curves with intervals), `phac_accumulation_chao2_by_threshold.tsv`. Prior version: `figures/scripts/plot_phac_diversity_phylum_landscape.py`; `figures/phac_diversity_phylum_landscape.png`/`.pdf`/`.tsv` — retained, since the per-phylum ratios quoted above come from it.

**The cluster long tail as two stacked bars** (`figures/phac_cluster_occupancy_spectrum.png`; `figures/scripts/plot_phac_cluster_occupancy_spectrum.py`) — the same 5 cluster-size buckets as the study heatmap, on all 38,744 phaC-positive genomes. Top bar: share of the 4,345 distinct clusters in each bucket. Bottom bar: share of the 61,219 genome–cluster pairs, where a genome counts once for every distinct cluster it carries (about 1.6 per genome) — not gene copies, and not a genome count. **40.3% of clusters are singletons but they are only 2.9% of genome–cluster pairs; the 2.4% of clusters found in more than 100 genomes account for 50.6% of pairs.** Most cluster diversity is rare; most genomes carry a few common lineages.

Drawn three times, and the version history is worth recording because the middle one was wrong: first on this 38,744-genome pool but with the bottom bar mislabelled "gene copies" when it was always genome–cluster pairs; then redrawn 2026-10-05 on the 31,446-genome subset, on the understanding that 38,744 was an unexplained join artifact; then restored 2026-10-06 to 38,744 once that number turned out to be the correct one and the smaller pool the artifact (§2). Only the label was ever wrong, so the original percentages stand.

**Files:** `figures/scripts/plot_phac_cluster_occupancy_spectrum.py`; `figures/phac_cluster_occupancy_spectrum.png`/`.pdf`, `figures/phac_cluster_occupancy_spectrum_stats.tsv`.

## 8. mcl-PHA precursor supply: the FAS-linked route (phaG) vs. the beta-oxidation-linked route (phaJ)

**Rebuilt 2026-09-22 against the corrected 31,464-genome phaC set.** A genome with phaC alone can make scl-PHA (via the canonical phaA+phaB route: acetyl-CoA condensed into (R)-3-hydroxybutyryl-CoA), but mcl-PHA needs a different, longer precursor, and there are two independent gene routes to it: `phaJ` ((R)-specific enoyl-CoA hydratase) is the **beta-oxidation-linked route** — it diverts an intermediate out of beta-oxidation, of fatty acids from the environment or a host — while `phaG` (3-hydroxyacyl-ACP:CoA transacylase) is the **fatty-acid-synthesis-linked (FAS-linked) route** — it connects the genome's own fatty-acid-synthesis pathway directly to PHA synthesis, pulling a monomer from there instead of from external fatty acid breakdown. The beta-oxidation-linked route is normally cheaper to run when fatty acids are available to break down, so a habitat or lineage leaning on phaG specifically is a plausible signal that fatty acids simply are not available there to break down — a lipid-poor niche. `figures/scripts/plot_phac_mcl_precursor_strategy.py` maps this onto full pathway architecture, then asks whether taxonomy or habitat drives the choice (`figures/phac_mcl_precursor_strategy.png`).

**phaG is still rare and still mostly an add-on, not a replacement for phaJ — though somewhat less rare than before.** Full architecture: ABJ 57.0% (17,944), AB-only 23.4% (7,361), phaC-only 10.4% (3,267), ABGJ 4.3% (1,363), J-only 3.7% (1,173), ABG 0.9% (270), G-only 0.2% (53), GJ 0.1% (33). Collapsed to an AB-independent "MCL precursor route" axis, phaG usage rose from 3.8% to **5.5%** of phaC-positive genomes — but **1,396/1,719 phaG-positive genomes (81.2%, up from 73.1%) still also carry phaJ**, so if anything the "hedge, not a replacement" pattern is now even more pronounced than before this fix.

**Taxonomy:** phaG usage still varies widely by phylum (≥200 phaC-positive each, `figures/phac_mcl_strategy_by_phylum.tsv`): Actinomycetota 9.0% (n=586), Pseudomonadota 5.9% (n=26,798, dominant phylum), Desulfobacterota 3.3% (n=337), Myxococcota 2.7% (n=337), down to SAR324 0.9% (n=540). Same qualitative story as before this fix — real taxonomic signal, needs the phylum-controlled habitat test below to separate from a habitat effect.

**Habitat, phylum-controlled** (Cochran-Mantel-Haenszel, same method as §5.3.1; `figures/phac_mcl_strategy_by_habitat.tsv`):

| Habitat | n | % phaG | % phaJ | CMH odds ratio | CMH p |
|---|---|---|---|---|---|
| Marine algae thallus | 254 | 10.6% | 80.7% | 1.62 | 0.041 |
| Sea ice | 191 | 8.9% | 72.8% | 1.84 | 0.015 |
| Hydrothermal vent fluid/plume | 127 | 7.9% | 68.5% | 2.40 | 0.007 |
| Cold seep sediment | 112 | 6.3% | 69.6% | 1.68 | 0.197 |
| Seawater | 19,694 | 5.0% | 60.8% | 1.35 | 2.1×10⁻⁵ |
| Animal bone biofilm | 204 | 4.9% | 74.0% | 1.01 | 0.967 |
| Marine biofilm | 986 | 4.9% | 71.5% | 0.99 | 0.974 |
| Estuarine water | 110 | 4.5% | 44.5% | 0.90 | 0.816 |
| Marine sediment | 1,835 | 4.0% | 63.5% | 1.02 | 0.901 |
| Coral tissue | 238 | 3.4% | 77.3% | 0.73 | 0.400 |
| Hydrothermal vent sediment | 110 | 2.7% | 77.3% | 0.68 | 0.512 |
| Brackish sea water | 587 | 2.7% | 45.7% | 0.57 | 0.025 |
| Estuarine sediment | 190 | 2.6% | 73.2% | 0.58 | 0.223 |
| Marine Porifera tissue | 2,614 | 1.8% | 84.0% | 0.44 | 2.2×10⁻⁸ |
| Marine Hydrozoa tissue | 440 | 0.5% | 86.8% | 0.09 | 2.9×10⁻⁵ |

**Zoomed-in view: all four routes at once, per habitat** (`figures/phac_mcl_route_habitat_heatmap.png`) — the table above only reports phaG/phaJ marginal rates; this heatmap adds phaAB (the canonical scl-PHA route) and "Both J&G" as two more columns and expresses every cell as log2 enrichment against the dataset-wide phaC-positive rate for that route (85.6% phaAB, 65.2% phaJ, 5.5% phaG, 4.4% Both J&G), with the same phylum-controlled CMH significance stars. Color is normalized per column, not globally — phaAB/phaJ's high baseline caps their possible log2 swing near ±0.6, while phaG/Both J&G's low baseline lets a handful of genomes move the number by several log2 units; a single shared scale would make the first two columns look uniformly blank next to the second two. Reading the clustered rows: **sea ice and marine algae thallus are the cleanest "genuinely favors the FAS-linked route" cases** — both significantly enriched across phaG (+0.74/+0.98) and Both J&G (+1.04/+1.17), not just phaG in isolation. **Hydrothermal vent fluid/plume shows the same pattern** (phaG +0.59*, Both J&G +0.89**), consistent with its appearance as a newly-significant elevated habitat above. At the other end, **marine Hydrozoa and Porifera tissue are the strongest phaG-depleted habitats by far** (Hydrozoa: phaG −3.27\*\*, Both J&G −3.71\*\*; Porifera: −1.56\*\*/−1.35\*\*) while simultaneously being *mildly but significantly enriched* for the canonical phaAB and phaJ routes — i.e. these host-tissue genomes lean hard on the beta-oxidation route (scavenging host lipids) and essentially exclude the FAS-linked alternative, not just "have less phaG than average." **Estuarine and brackish water stand out as phaJ-specific depletions** (−0.55\*\*/−0.51\*\*) without a correspondingly strong phaG signal — a different shape from the tissue habitats. Cold seep sediment's phaG cell (+0.28) is visibly warm-toned in this per-column view but carries no significance stars, the same "not significant" result as the table above, now visible directly rather than only inferable from the p-value column. Full per-habitat, per-route table (including raw %, CMH OR, CMH p for all four routes) in `figures/phac_mcl_route_habitat_heatmap.tsv`.

**The picture shifted in a real way, not just smaller numbers — worth being direct about which parts of the earlier finding survive and which do not.** Cold seep sediment and marine biofilm, previously reported as significantly phaG-elevated, are **no longer significant** (p=0.197, p=0.974) — that part of the original finding does not survive this deeper correction. Algae thallus and sea ice remain significantly elevated, though less strongly than before (OR 2.21→1.62, 2.07→1.84). A genuinely new significant result appears: **hydrothermal vent fluid/plume is now elevated** (OR 2.40, p=0.007) — not flagged at all in the earlier pass. **Seawater**, the dominant background category, is now also significantly elevated (OR 1.35, p=2×10⁻⁵) — a small effect size but the huge n makes it statistically solid; read this as "not really a meaningful habitat effect for the default bucket," the same way §5.3.1 treats seawater's other results. **What has stayed completely consistent across both passes: the two host-associated animal-tissue habitats remain significantly and strongly *depleted* for phaG** — sponge tissue (OR 0.51→0.44, p=2.2×10⁻⁸) and hydrozoa tissue (OR 0.26→0.09, p=2.9×10⁻⁵, now even more depleted) — both showing very high phaJ instead (84.0%, 86.8%). That depletion in exactly the habitats where scavengeable host lipids should be most abundant is the part of the lipid-availability hypothesis with the most consistent support across both corrections; the "which specific oligotrophic habitats show elevation" side of the story is less stable and should be held more loosely.

**Files:** `figures/scripts/plot_phac_mcl_precursor_strategy.py`, `figures/scripts/plot_phac_mcl_route_habitat_heatmap.py`, `figures/scripts/_stats_utils.py`; `figures/phac_mcl_precursor_strategy.png`/`.pdf`, `figures/phac_mcl_strategy_by_phylum.tsv`, `figures/phac_mcl_strategy_by_habitat.tsv`, `figures/phac_mcl_route_habitat_heatmap.png`/`.pdf`/`.tsv`.

## 9. Multiple phaC copies per genome

**Rebuilt 2026-09-22 against the corrected 31,464-genome phaC set.** Using `n_phaC` directly from `genome_family_matrix.tsv`: 62.3% (19,587) are single-copy, and 37.7% (11,877) carry **two or more** — a modest drop from the pre-fix 39.2%, and max copy count fell from 30 to **10** (§3), consistent with the excluded 152 references having been a real (if partial) contributor to the implausible tail (`figures/phac_multicopy_genomes.png`).

**Contamination check — still looks like real biology, not binning artifacts.** Mean contamination stays essentially flat across copy-count buckets: 1.41% (1 copy), 1.40% (2), 1.56% (3-4), 1.62% (5-9), 1.60% (10+, n=3 — wide error bar at that size, but the point estimate is still not elevated). Same conclusion as before this fix: no population-level evidence that multi-copy phaC is predominantly a contamination artifact.

**Taxonomy:** Desulfobacterota_B 52.6% (n=232), Desulfobacterota 50.7% (n=337), Myxococcota 47.8% (n=337), Pseudomonadota 41.2% (n=26,798, dominant phylum) down to Chloroflexota 12.0% (n=492) and Acidobacteriota 5.6% (n=249).

**Habitat pattern changed more substantially than §3's headline tiers did — genuinely new leaders, not just smaller numbers.** Phylum-controlled CMH test (overall rate 37.7%): **Marine Hydrozoa tissue is now the top habitat** (65.2%, OR 3.32, p=3.4×10⁻³³) and **coral tissue is newly strongly significant** (57.1%, OR 3.12, p=1.8×10⁻¹⁵) — neither was the clear leader before. Meanwhile **marine algae thallus and marine Porifera (sponge) tissue, both significant before this fix, are no longer significant** (p=0.693, p=0.093) — that part of the earlier finding does not survive. Newly or still significant on the elevated side: animal bone biofilm (52.5%, OR 1.70), sea ice (49.7%, OR 1.53), estuarine sediment (47.4%, OR 1.48), marine biofilm (46.6%, OR 1.39), hydrothermal vent sediment (46.4%, OR 1.66), marine sediment (38.3%, OR 1.28). Significantly *depleted*: seawater (35.6%, OR 0.74), brackish water (25.2%, OR 0.53), and **estuarine water, newly significant on the depleted side** (16.4%, OR 0.30, p=5.4×10⁻⁷). The broad-strokes story survives — host-associated and structurally-complex habitats skew toward carrying more phaC copies, open water skews toward fewer — but which *specific* habitats anchor that story has shifted enough between corrections that individual habitat rankings here should be held loosely, not treated as stable findings to build further conclusions on without re-checking.

**Rebuilt again 2026-09-24 with two small corrections, following section 9.12's structural resolution of the no_hmm_triad_support population.** n_phaC is decremented by 1 for every genome carrying one of the 19 section-9.12-excluded target_ids (23 genomes affected — a few of the 19 are NR100 representatives shared across more than one genome — 21 of those 23 drop out of the phaC-positive set entirely, having been single-copy on just that one now-excluded target), and the 85 genomes section 9.3's composite audit called `likely_artifact` are dropped outright rather than decremented (that call already means the genome's own copies mostly fail the triad-completeness/distinct-cluster checks). Both are small corrections against 31,464 genomes, and the result confirms that: **31,358 phaC-positive genomes, 62.4% (19,568) single-copy, 37.6% (11,790) multi-copy** — a 0.1-point shift from the pre-correction numbers directly above, nothing that changes the shape of the distribution (panel A) or the contamination-by-copy-count pattern (panel B, still flat). **The habitat pattern is stable under this correction too** — this directly re-answers the "is the habitat pattern real" question the previous paragraph flagged as shifting between corrections: Marine Hydrozoa tissue (65.2%, OR 3.35, p=3.0×10⁻³³) and coral tissue (57.0%, OR 3.12, p=2.0×10⁻¹⁵) remain the two clear leaders, in the same order, at essentially the same effect sizes, and the same 6 habitats remain significantly elevated (animal bone biofilm, sea ice, hydrothermal vent fluid/plume, estuarine sediment, marine biofilm, hydrothermal vent sediment, plus marine sediment just above the overall rate) with the same 3 significantly depleted (seawater, brackish water, estuarine water) — this specific ranking held up against a real, checked correction, not just a re-run with the same data, so it can now be treated with more confidence than the previous paragraph's own caveat allowed. Full updated table in `figures/phac_multicopy_by_habitat.tsv`.

**Files:** `figures/scripts/plot_phac_multicopy_genomes.py`; `figures/phac_multicopy_genomes.png`/`.pdf`, `figures/phac_multicopy_by_phylum.tsv`, `figures/phac_multicopy_by_habitat.tsv`.

### 9.1 Deep dive: the ≥5-copy tail (`figures/phac_high_copy_deep_dive.png`)

**≥2 copies is common (37.7%, above); ≥5 is the genuinely unusual case this subsection asks about specifically.** 239 of 31,464 phaC-positive genomes (0.76%) carry 5 or more copies. Four questions, in order:

**Do a few species account for most of them? No.** The 239 genomes span 145 distinct species; the top 5 species account for only 41 of them (17.2%) — not a small-species story. The single largest species contributor, *Legionella pneumophila* (20 genomes, 8.4% of the tail), is a red herring for a different reason (next paragraph). What actually structures this tail is **site, not species**: four studies — `CARD22-1` (Red Sea coral tissue), `CHAS20-1` (Tahiti/Moorea sediment), `DONG22-1` (South China Sea sediment), and `CAOS20-1` (Southern Ocean seawater) — show 3-5.5× the dataset-wide ≥5-copy rate (2.3-4.2% vs. 0.76% overall), and within each study the elevated genomes span **33 to 93 distinct genera** (`figures/phac_high_copy_by_study.tsv`) — dozens of taxonomically unrelated lineages all showing elevated copy number at the same site, not one expanding lineage.

**Are we sure all their phaC calls are legit? Mostly, but weaker than first reported here — a real measurement bug was found and corrected while following up with a Legionella-specific deep dive (see below).** Using the corrected NR100 target_id↔genome join (not `phac_sequence_evidence.tsv`'s own `genome` column, which names only one arbitrary genome per NR100-deduplicated target_id and silently misses the rest — the same confound flagged in §9's own script docstring) still gets every individual copy correctly attributed to its own genome, but this section originally read per-target legitimacy off `phac_sequence_evidence.tsv`'s `evidence_tier` column, and that column turns out not to be a per-target measurement at all: per `catalytic_domain/build_sequence_evidence_table.py`, it is each GENOME's *best* tier, broadcast onto every target belonging to that genome. For a single-copy genome that's harmless. For a multi-copy genome it means one truly triad-complete copy is enough to label *every* copy of that genome "Catalytic triad complete," including copies with zero of the three catalytic residues — exactly the population this section is about. Re-checked against `catalytic_domain/phac_catalytic_triad.tsv`'s own per-target `triad_complete` column, the **true rate is 71.6% (716/1,000 distinct target_ids)**, not 98.8% — still a majority, but a meaningfully weaker legitimacy bar than first reported, and the dataset-wide §4 table is very mildly inflated by the same mechanism (89.5% of targets it tags "Catalytic triad complete" are actually complete at the per-target level — small overall since most of the dataset is single-copy, where the bug has no effect). Contamination for the MAG-derived high-copy genomes is modestly elevated (mean 2.16% vs. 1.53% dataset-wide) but nowhere near typical MAG-quality-failure territory (max 9.55%). Within a genome, its own copies are usually clearly divergent from each other (median 74.9% pairwise identity; only 3.3% of comparable pairs ≥95% identical) — the opposite of the near-100%-identical signature a simple assembly-duplication artifact (the same gene mis-called twice) would leave. But the taxonomic-diversity pattern above — dozens of unrelated genera all elevated at the same four sites — is exactly the shape a shared technical effect (e.g. strain heterogeneity in a co-assembly causing spurious extra gene calls across many bins from one sample) would produce, and is a less parsimonious fit for "dozens of unrelated lineages independently evolved multi-copy phaC at the same reef/sediment/water sample." **Left as an open question, not resolved either way** — distinguishing the two would need re-examining those specific samples' assemblies directly, out of scope here. (§9.2 below shows a second, independently checkable mechanism for the same "is it legit" question in isolate genomes specifically: NCBI's own per-assembly quality flags.)

**Where in the world?** 92/239 (38.5%) are `RSGB23-1` genomes — a bulk NCBI RefSeq isolate-genome import with **no habitat or location metadata for any of its 12,683 genomes** (confirmed directly, not just missing for this subset) — these cannot be placed geographically or ecologically at all, and *Legionella pneumophila*, an intracellular pathogen with no plausible marine sampling context, is entirely a product of this batch (all 20 of its genomes are RSGB23-1). Of the remaining 147 located, MAG-derived genomes: the single most concentrated site is Southern Ocean seawater off the Antarctic Peninsula (`CAOS20-1`, one site, 15 genomes across 7+ genera), followed by a Red Sea reef site carrying both `CARD22-1`'s coral-tissue genomes and `WANG22-1`'s biofilm genomes at essentially the same coordinates (~9 genomes combined), Gulf of Mexico sediment (`ATLA15-1`, 6 genomes), and a Darwin, Australia seawater site (`BPAM22-1`, *Bradyrhizobium denitrificans* — 3 near-identical genomes each with 10 copies, this dataset's maximum).

**Which habitats and species?** Among the 147 located genomes: seawater dominates (95, 65%), then marine sediment (26, 18%), with marine biofilm, coral tissue, sponge tissue, and sea ice each contributing a handful. Taxonomically, most of the tail is **unnamed/novel GTDB lineages** (placeholder genus codes like `UBA1479`, `JAKSBE01`, `CANJQJ01`) rather than well-characterized reference species — consistent with this extreme tail being concentrated in under-studied taxa. Among recognizable genera: *Sulfitobacter*, *Novosphingobium*, *Bradyrhizobium*, *Desulfoluna*, *Marinobacter*, and *Antarctobacter* each appear multiple times.

**Files:** `figures/scripts/plot_phac_high_copy_deep_dive.py`; `figures/phac_high_copy_deep_dive.png`/`.pdf`, `figures/phac_high_copy_genomes.tsv` (full 239-genome listing), `figures/phac_high_copy_by_study.tsv`.

### 9.2 Legionella deep dive (`figures/legionella_phac_deep_dive.png`)

*Legionella pneumophila* was the single largest species contributor to §9.1's tail (20/239 genomes, all from the location-blind `RSGB23-1` isolate-genome batch). Since RSGB23-1 genomes are NCBI RefSeq isolate assemblies (not MAGs), they carry something the MAG-derived genomes don't: NCBI's own per-assembly quality metadata, fetched directly for a handful of genomes — a second, independent way to check legitimacy beyond the sequence-level checks above.

**Copy-number matrix** (`figures/legionella_phac_copy_matrix.tsv`, all 66 Legionella genomes): 64/66 are phaC-positive, and within that, **49/51 *L. pneumophila* genomes (96%) carry phaC** — the highest, most consistent species-level prevalence seen anywhere in this project, not a coincidence of a couple of odd genomes. Copy number spans 1–9 across the genus, with two genomes tied for the dataset's maximum (9 copies): `RSGB23-1_GCF-000500125-V1` (*L. pneumophila* "W1046") and `RSGB23-1_GCF-002082905-V2` (*L. anisa* "FDAARGOS_200").

**Those two maximum-copy genomes tell opposite stories — and NCBI's own assembly-quality flags explain why.** GCF_000500125.1 (W1046) is **RefSeq-suppressed for "many frameshifted proteins"**: 440 contigs, N50 only 16.5kb, 36.9% of its annotated genes are pseudogenes, CheckM completeness 66.75%. GCF_002082905.2 (FDAARGOS_200) is the opposite: an FDA-ARGOS reference-quality, PacBio+Illumina hybrid assembly, 4 contigs, N50 4.2Mb, 99.76% complete, only 1.7% pseudogenes, not suppressed. Two more high-copy genomes checked the same way, `L. pneumophila` "GC05" (n=6) and `Legionella sp.` "PC1000" (n=7), are both good/complete assemblies (98.9%/99.7% complete, <2.2% pseudogenes). **Per-target triad-completeness tracks this almost perfectly**: W1046 (suppressed) — 2/9 (22%) truly triad-complete; GC05, PC1000, FDAARGOS_200 (all good assemblies) — 83–89% triad-complete. This was checked manually for 4 of the 27 high-copy Legionella genomes (not automated dataset-wide, though §9.3 below scripts the same core check across the whole multi-copy population), but the pattern is clean enough to trust as a general mechanism: a fragmented, frameshift-riddled assembly inflates apparent phaC copy number with broken gene pieces, not real paralogs.

**Do the proteins form distinct clusters, or overlap? Opposite answers again.** At 70%-identity clustering, W1046's 9 copies fall into only **5 distinct clusters** (some copies are near-duplicates of each other — consistent with fragmentation splitting one real gene into several highly similar pieces); FDAARGOS_200's 9 copies fall into **9 distinct clusters, no two alike** — genuinely diverse paralogs, not redundant fragments.

**Coverage, length, and fragments.** W1046's copies: two are full-length and complete (581aa/596aa, target-coverage 0.97–0.99), the other seven are short (96–529aa, most under 230aa) with low target-coverage (0.15–0.61) — textbook partial/fragmentary ORF calls. FDAARGOS_200's copies: seven of nine are full-length (553–598aa, target-coverage 0.67–1.0, several at 100% identity to their best reference match), only one is short (379aa, low coverage). A neighbor-joining tree built directly from the sequences (pure Biopython pairwise alignment — no external aligner was available in this environment; see script docstring) makes the same split visually obvious: W1046's tree mixes long triad-complete branches with short fragment branches at shallow, ambiguous depths, while FDAARGOS_200's tree cleanly separates genuinely divergent, mostly triad-complete paralogs.

**Genomic location: same story a third way.** W1046's copies sit on five different, mostly single-gene scaffolds (`scaffold_42`, `_193`, `_319`, `_360`, `_370`) — consistent with a fragmented draft assembly where short contigs break genes apart. FDAARGOS_200's copies are almost all on one scaffold (`scaffold_1`, presumably the main chromosome, positions 807–3081 — spread across the genome, not one tight operon, except for three genes at positions 3077/3079/3081 forming a plausible small local cluster), with two more on a separate, smaller `scaffold_3` — worth flagging as a candidate second replicon (plasmid or secondary chromosome piece), though this can't be confirmed without the genome's own NCBI replicon annotation.

**Do high-copy Legionella have larger/more complex PHA pathway architectures overall? Yes, strongly — but likely the same artifact, not coordinated biology.** Across all 64 Legionella genomes, n_phaC correlates with n_phaZ (r=0.87), n_phaA and n_phaB (r=0.75 each), and n_phaJ (r=0.69); high-copy genomes (≥5 phaC, n=27) average 10× more phaA, 16× more phaB, and 5.6× more phaZ than low-copy genomes (≤2 phaC, n=27) — a broad, genome-wide inflation across nearly every PHA gene family at once (phaE, phaG, phaP, phaI, phaM, phaD, phaQ are uniformly absent in this genus regardless of copy number, so the correlation isn't universal). Given the assembly-quality finding directly above, the most parsimonious reading is that a fragmented, frameshift-heavy assembly breaks up *every* gene family's calls proportionally, not just phaC's — this correlation is very likely mostly measuring assembly quality, not real coordinated pha-operon proliferation, though a real component can't be ruled out without checking each gene family's own fragment lengths the way this section did for phaC.

**Files:** `figures/scripts/plot_legionella_phac_deep_dive.py`; `figures/legionella_phac_deep_dive.png`/`.pdf`, `figures/legionella_phac_copy_matrix.tsv` (all 66 genomes), `figures/legionella_phac_top2_paralogs.tsv` (per-copy detail for the two 9-copy genomes).

### 9.3 Scripted legitimacy audit, every genome with >2 phaC copies

§9.1 and §9.2's checks (per-target triad-completeness, 70%-cluster distinctness, protein length, contamination, and — for the handful of Legionella isolates checked by hand — NCBI assembly-quality flags) don't scale one genome at a time. This section scripts the four checks that *are* locally computable at scale (no network calls, so the NCBI-suppression check itself isn't included) and runs them against **every genome with n_phaC≥3** (3,176 genomes, 10.1% of the phaC-positive dataset), to get an approximate legit-vs-artifact split before picking specific genomes for further deep-dive figures.

**Method, exactly as scripted** (`figures/scripts/audit_multicopy_phac_genomes.py`):
- **pct_triad_complete** — of a genome's own target_ids (via the corrected NR100 join, not `genome_family_matrix.tsv`'s `n_phaC`, which §9.2 showed can undercount by 5-6× for some genomes), the fraction with `triad_complete=True` in `catalytic_domain/phac_catalytic_triad.tsv`'s own per-target column — the same real per-target signal §9.1's correction established, not the genome-broadcast one.
- **pct_full_length** — fraction of own targets ≥500aa (a deliberately generous floor below the reference set's own median full-length of 563-591aa, meant to catch obvious fragments like §9.2's 96-367aa W1046 pieces without penalizing real length variation).
- **pct_distinct_clusters** — distinct 70%-identity clusters ÷ number of own targets; 1.0 means every copy is a genuinely distinct paralog, well below 1.0 means some copies are near-duplicates of each other (the fragmentation signature §9.2 found in W1046: 5 clusters for 9 copies, vs. FDAARGOS_200's 9 for 9).
- **checkm_completeness / checkm_contamination** — from `phaC_unique_targets_with_metadata_depth.tsv`, available locally for both MAG and isolate genomes. Weaker signal than the three above: confirmed directly that it can disagree substantially with NCBI's own per-assembly figure (W1046 shows 96.0% complete here vs. NCBI's 66.75%) — used only as a contamination gate, not as the primary call.
- **n_phaC_contigs / max_phaC_on_single_contig** — among the subset of a genome's own targets whose `phaC_cluster_sequences.faa` "rep=" example happens to be that same genome (a lower bound, not exhaustive — reported alongside `n_phaC_contigs_known_of` so per-genome trust can be judged): the number of distinct scaffolds those targets fall on, and the largest number found on any one scaffold. Added after §9.4's single-genome case found a real phaE-phaC-phaJ tandem cluster on one contig — these two columns let that pattern (several copies piled on one contig, vs. spread across many) be scanned for across the whole multi-copy population instead of found by chance. Local-only, same as the checks above; for any specific genome shortlisted from this table for a real deep dive, a direct fetch of its own gene calls (as done for §9.4's CARD22-1 genome) resolves the "known_of" gap completely — not done for all 3,176 genomes here, only worth it by hand for whichever few get picked next.

**Composite call** (stated thresholds, not a black-box score, calibrated only against §9.2's two hand-checked extremes — W1046: 0.22 triad/0.56 clusters; FDAARGOS_200: 0.89 triad/1.0 clusters): `likely_legit` if pct_triad_complete≥0.6 **and** pct_distinct_clusters≥0.6 **and** contamination (if known) ≤10%; `likely_artifact` if pct_triad_complete<0.3 **or** pct_distinct_clusters<0.3 **or** contamination >10%; `uncertain` otherwise; `insufficient_data` if triad or cluster data is missing for that genome (rare — coverage was 7,943/7,943 targets for both in this run).

**Result: most multi-copy genomes look legitimate by these checks.** 2,727/3,176 (85.9%) call `likely_legit`, 364 (11.5%) `uncertain`, only 85 (2.7%) `likely_artifact`. Isolate genomes score slightly *better* than MAGs (91% vs. 85% likely_legit) — consistent with §9.2's finding that assembly fragmentation, not binning contamination, is the dominant failure mode, since isolate assemblies vary in contig-level quality too but aren't subject to metagenomic binning error at all. By copy count: 3-4 copies (n=2,897) 86% legit; 5-9 copies (n=276) 83% legit; the 3 genomes with 10+ copies are all `uncertain`. **Read this as an upper bound on the legit fraction, not a final verdict** — the composite call only uses signals cheap enough to run at this scale; §9.2's NCBI-suppression check (the single clearest signal found so far) isn't included, and a small number of `likely_legit` calls could still fail that check the way GC05/PC1000/FDAARGOS_200 passed it and W1046 didn't.

**Files:** `figures/scripts/audit_multicopy_phac_genomes.py`; `figures/phac_multicopy_legitimacy_audit.tsv` (3,176 genomes, one row per genome — no figure, this is a scanning/triage table for picking future deep-dive candidates).

### 9.4 One genome, close up: CARD22-1_SAMN24292811_MAG_00000010 (`figures/card22_desulfoluna_phac_deep_dive.png`)

Picked from §9.3's audit survivors deliberately, not just by raw copy count: an uncultured *Desulfoluna* MAG from Red Sea coral tissue (*Goniastrea edwardsi*, 22.18°N 39.02°E, study CARD22-1) with 7 phaC copies, all 7 in distinct 70%-identity clusters, 99.35% complete / 1.77% contamination, `likely_legit`. A real environmental sample at a specific location with a clean bin — not a location-blind isolate batch (§9.2) or the fragmented-assembly risk §9.2 flagged.

**Do the copies form one clade (recent duplication) or fall into different classes (independent acquisitions)? Clearly the latter.** A neighbor-joining tree (Biopython pairwise BLOSUM62 alignment, no external aligner) splits cleanly into two groups, not one: a Class III-leaning trio and a Class I-leaning quartet. Pairwise %identity across all 7 copies is mostly 26-32% — only two pairs exceed 55% (58%, 67%), both well short of the >90% a recent duplication would show. This genome's phaC expansion reads as accumulated independent acquisitions/divergence, not a recent tandem-duplication event.

**Structural class, from live HMM scoring, not a proxy.** All 6 profile HMMs already used dataset-wide for the HMM-supported evidence tier (Pfam PF07167, this project's own 625-column custom HMM, NCBIFam TIGR01838/1839/1836 for Class I/II/III, PANTHER PTHR36837) were run directly against these 7 sequences with `pyhmmer` (pure-Python, no external binary — the committed `.hmm` files under `phac_recovery/hmm/` are enough), giving real bit scores/e-values per model instead of the binary presence signal used elsewhere. Two copies (both 372-380aa, the pair described next) **officially pass** TIGR01836's own curated trusted cutoff for Class III. Two more score highest on TIGR01838 (Class I) but fall short of *that* model's official cutoff — informative as "Class I-leaning" but not a certified call. The remaining three (the two longest, most divergent copies, and one weak all-around hit) don't clear any class's official threshold.

**Contig map: a real phaE-phaC-phaJ operon.** On `scaffold_12`, three genes sit immediately adjacent, same strand, tight spacing (13bp and 90bp gaps): phaE, then a phaC copy that is one of the two officially-Class-III-confirmed synthases, then phaJ. This is textbook Class III PHA synthase architecture — Class III phaC is a catalytic subunit that functions as a heterodimer with phaE, and this genome (`genome_family_matrix.tsv`) does carry exactly one phaE — plus a beta-oxidation-linked precursor gene (phaJ) right next door. `scaffold_9` carries a second, different pair: a Class I-leaning copy immediately followed by the other officially-Class-III copy — two different classes sitting side by side, not fused, not near-duplicates (28% identity to each other). `scaffold_1` carries two more phaC copies (both Class I-leaning) plus several phaA/phaB genes elsewhere on the same ~1,100-gene scaffold, not physically clustered with either phaC copy. `scaffold_2` and `scaffold_27` each carry one isolated phaC copy with no other pha-family gene nearby on that scaffold (checked directly against this genome's full prodigal gene set, not assumed).

**One finding that qualifies the "7 legitimate copies" headline: two of them may not be phaC at all.** The two longest, most divergent copies (708aa and 736aa — notably longer than this project's own ~560-600aa reference median) are the two that scored weakest across the class-specific HMMs, hitting only Pfam-adjacent signal, and cross-checking against this genome's own independently-computed phaZ-family (depolymerase) candidate table found both score *higher* against their best phaZ match (44.8%, 43.6% identity) than against their best phaC match (39.0%, 41.0%). PhaC and PhaZ share the same alpha/beta-hydrolase fold and catalytic-triad architecture, so this is a real, unresolved ambiguity, not a lookup error — these two are flagged `phaC?` throughout the figure. The other 5 copies show no such ambiguity. Net effect: closer to 5 confidently-phaC copies plus 2 genuinely uncertain ones than a clean 7.

**Provenance note:** the contig positions for the non-phaC pha genes (phaA/B/E/J) required data this repo doesn't cache locally — this genome's own prodigal gene calls and the specific UniProt sequences its own phaA/B/E/J/Z hits were matched to — fetched directly from the OMDB mirror and UniProt for this one genome and recorded as documented constants in the script (same treatment as §9.2's manually-checked NCBI assembly-quality data). The tree, %identity matrix, and structural-class HMM scoring are fully live/reproducible with no network dependency.

**Files:** `figures/scripts/plot_card22_desulfoluna_phac_deep_dive.py`; `figures/card22_desulfoluna_phac_deep_dive.png`/`.pdf`, `figures/card22_desulfoluna_phac_paralogs.tsv`.

**%identity heatmap recreated 2026-09-25** (`figures/card22_desulfoluna_identity_heatmap.png`, `figures/scripts/plot_deep_dive_identity_heatmaps.py`) — same BLOSUM62 pairwise method, now scoped to triad-complete copies only (§9.12's structural check): 6 of the 7 raw copies (`...041187467` fails structurally). Identity spread is essentially unchanged from the original 7-copy figure — still mostly 26-32%, with one real outlier pair (`...187468`/`...187880`, both Class III-confirmed, 58%) and one weak one (`...184878`/`...189118`, the two phaC/phaZ-ambiguous copies, 43%).

### 9.5 A conserved gene family, checked across 6 genomes: Modicisalibacter zincidurans (`figures/modicisalibacter_phac_deep_dive.png`)

Picked for biotechnology/synbio potential, against two explicit criteria: copy count above the ~5-copy literature maximum, and enough sister genomes of the same species to check whether the paralogs are conserved or one-off. Two candidates were compared head-to-head before choosing:

- **`Unknown HK1`** (an unnamed lineage) had a 7-copy genome and 167 phaC-positive sister genomes across 10 studies — looked strong on paper, but the **median** copy count across those 167 genomes is only 2. The 7-copy genome is an outlier for the species, not typical — failed the "median ≥3" bar set before looking.
- **`Modicisalibacter zincidurans`** (Halomonadaceae, Gammaproteobacteria — the same family as *Halomonas bluephagenesis*, an already-commercialized halotolerant PHA-production chassis) has only 6 sister genomes and none above 5 copies, but checking all 6 genomes' phaC target_ids by 70%-identity cluster found **three paralogs present as orthologous clusters in literally all 6 independently-sequenced genomes** (5 different studies plus one NCBI RefSeq isolate reference), each with near-identical %identity-to-reference and length every time it appears (e.g. one paralog is always ~640aa at 75% identity, in every genome that carries it). A 4th paralog appears in 2 of 6 genomes at 97-99% identity. This is about as clean a "real, conserved, species-level gene family" signal as this kind of check produces, and won the comparison outright.

**Species-level pattern isn't full confidence in every copy: two more layers of nuance, both new findings from this genome specifically.** First, live HMM scoring (the same 6 profile HMMs as §9.4, via `pyhmmer`) found a real disagreement between signals: the paralog with the strongest reference-identity match in every genome that carries it (738aa, 69-75% identity) scores weakly on every TIGRFAM class model and has **no Pfam PF07167 hit at all** — reference-identity confidence and structural-HMM confidence do not always agree, and this is flagged directly rather than picking one signal to trust silently. Second, the pan-genome-universal paralog (present in all 6 genomes, ~561aa) scores comparably-to-higher against this genome's own phaZ (depolymerase) candidates (44.5%/46.1%) than against phaC references (43.5%/43.9%) — the same phaC-vs-phaZ ambiguity §9.4 found in the CARD22-1 genome, here affecting the *most conserved* paralog, not a rare fragment. Net picture: of the 3 universally-conserved paralogs, one is confidently phaC (Class I, passes the official trusted cutoff), one is confidently phaC by reference identity but structurally atypical, and one is genuinely ambiguous phaC/phaZ despite being present in every genome checked.

**Contig map: a real phaB-phaA-phaB-phaB-phaA-phaC gene cluster.** Fetching this genome's own gene calls directly (same one-off, documented method as §9.4 — this genome's `.genes.faa.gz` from the OMDB mirror, UniProt sequences for its own phaA/phaB/phaZ hits, searched with `pyhmmer` against just the genes on its two phaC-bearing scaffolds) found a dense, ordered run of phaB, phaA, phaB, phaB, phaA, then two phaC copies, all within a ~13-gene window on one scaffold — the canonical PHA-biosynthesis arrangement (phaA+phaB build the precursor, phaC polymerizes it) sitting together as one physical unit. That is exactly the shape of gene cluster that is easiest to move into a heterologous host as a single operon, which is the concrete link back to the synbio-potential framing this genome was picked for.

**Files:** `figures/scripts/plot_modicisalibacter_phac_deep_dive.py`; `figures/modicisalibacter_phac_deep_dive.png`/`.pdf`, `figures/modicisalibacter_phac_paralogs.tsv`, `figures/modicisalibacter_cross_genome_conservation.tsv`.

**%identity heatmap recreated 2026-09-25** (`figures/modicisalibacter_identity_heatmap.png`, `figures/scripts/plot_deep_dive_identity_heatmaps.py`) — same method, triad-complete filter applied: all 5 raw copies pass (no change in count). One real surprise the original figure's tree view didn't make this explicit: `...054866076` and `...246007752` — both members of the pan-genome-universal, phaC/phaZ-ambiguous cluster `...783925` — are 85% identical to each other, by far the closest pair in the whole matrix (everything else stays at 29-46%). This genome carries two near-duplicate copies of that one paralog, not just one.

**Addendum: do these 4 paralogs have relatives beyond the species — does the pattern span the family, not just Modicisalibacter?** Checked directly by finding the full genome-wide membership of each paralog's 70%-identity cluster (not just the 6 sister genomes) — Halomonadaceae has 436 phaC-positive genomes total across 12 genera (Vreelandella 311, Cobetia 35, **Halomonas 31**, Chromohalobacter 14, Modicisalibacter 9, and 7 smaller genera), so there is real family-wide material to check against. Three of the four paralogs do have broader relatives, and two are far more widely shared than "family-specific":
- **Cluster ...602748** (the Class I-confirmed paralog): 43 genomes — Cobetia (28), Vreelandella (8), Modicisalibacter (7). Genuinely Halomonadaceae-specific.
- **Cluster ...783925** (the phaC/phaZ-ambiguous, Q5P962-linked paralog): **159 genomes**, dominated by *Marinobacter* (116, a different family entirely) with Cobetia/Salinicola/**Halomonas**/Modicisalibacter/Vreelandella/Onishia/Billgrantia/Franzmannia making up the rest. This reframes the earlier "sequence-ambiguous, hard-to-classify" reading: it is not a rare oddity, it is a large, well-populated, cross-family lineage that this project's specific HMMs simply do not have a good profile for — consistent with §9.7's structural resolution of it as real.
- **Cluster ...282509** (98.8% structural identity to its reference): 73 genomes spanning **27 different genera** across multiple orders entirely outside Halomonadaceae (UBA1479, Tistrella, Parvibaculum, Sulfitobacter, Halomonas, Hyphomicrobium_A, Thalassospira, and 20 more at 1-5 genomes each) — the most cosmopolitan of the four, not family-specific at all.
- **Cluster ...753017** (the 738aa paralog, structurally confirmed real in §9.7 despite weak HMM scores): 6 genomes, **all Modicisalibacter** — the one paralog with no relatives found beyond the genus, and by that measure the most taxonomically novel of the four.

Net picture: this genome's phaC repertoire is not a self-contained species-level curiosity — 3 of 4 paralogs connect to a real, larger, checkable population (two of them far beyond Halomonadaceae), which is exactly the kind of breadth that would matter for picking this lineage's PHA machinery for further work rather than a one-off.

### 9.5.1 The Unknown-HK1 deep dive §9.5 never did (`figures/hk1_phac_identity_heatmap.png`, `figures/hk1_phac_contig_map.png`)

§9.5 compared Unknown HK1 against Modicisalibacter zincidurans and picked Modicisalibacter, but never actually looked closely at HK1's own single highest-copy genome the way §9.4/9.5 did for their picks. Picked up directly on request, scoped to two things — the NJ-tree and structural-class-HMM-scoring parts of those older deep dives are now superseded by real ESMFold structures (§9.11-9.12), so this doesn't repeat them.

**Genome: `CHAS20-1_SAMN14350117_MAG_00000061`** — the single highest-copy HK1 genome (7 phaC copies, matching §9.5's own "had a 7-copy genome" mention of this lineage), Pacific marine sediment (-17.47°, -149.78°), 77.5% complete / 8.5% contamination (below the 10% `likely_artifact` gate, §9.3). A rich PHA gene repertoire otherwise (`n_families_present=10`: phaA=9, phaB=16, phaJ=7, phaZ=9, phaG/phaY/phaP/phaF=1 each, phaR_regulator=2) but **no phaE at all** — rules out Class III's phaE-dependent heterodimer mechanism for this genome specifically.

**All 7 copies have a folded PDB (unlike CARD22-1/Modicisalibacter's partial coverage) and all 7 are structurally triad-complete** (`find_structural_triad.py`'s geometric check, §9.12) — including the 737aa copy (`...711722`, the longest/most divergent, matching best to the same weakly-annotated Q5P962 reference flagged in §9.7/9.12), which the older alignment-column method calls `triad_complete=False`. Same "hmmalign misses it in long divergent sequences" pattern already found in CARD22-1's 708aa copy — structurally, all 7 are real, intact active sites, no exceptions.

**%identity heatmap**: pairwise identity ranges 26-61% — no pair exceeds 61%, most pairs sit in the 30-40% range. Independent acquisitions/divergence, not a recently-duplicated family, the same pattern §9.4 found in CARD22-1 (whose 7 copies were mostly 26-32% to each other). Two loosely-related sub-pairs stand out weakly above the rest: `...713384`/`...712486`/`...715851` cluster at 59-61% to each other while everything else stays below 44%.

**Contig map, with an honest gap**: all 7 copies sit on 7 *different* scaffolds — no operon-style co-location at all, unlike CARD22-1's real phaE-phaC-phaJ operon or Modicisalibacter's phaB-phaA-phaC cluster. Neighboring phaA/B/E/J/Z genes are not shown on this map, unlike those two: checked directly (2026-09-25) that the OMDB mirror those two deep dives fetched individual per-genome gene-call files from has since been reorganized (per the directory's own 2026-08-25 timestamp) into one ~4.6GB `.tar` archive per whole study, with individual per-genome files no longer served — impractical to download just for one genome's gene positions. Given all 7 copies are already on 7 separate scaffolds, a neighbor-gene overlay was never going to show CARD22-1/Modicisalibacter-style operon structure anyway; the fragmented, one-gene-per-scaffold picture is the real result of what's actually checkable here.

**Files:** `figures/scripts/plot_hk1_phac_deep_dive.py`; `figures/hk1_phac_identity_heatmap.png`/`.pdf`, `figures/hk1_phac_contig_map.png`/`.pdf`, `figures/hk1_phac_paralogs.tsv`.

### 9.6 Rebuilt the ESMFold "uncertain" input set around what §9.1–9.5 actually found uncertain

§6's original `structure_prediction/uncertain_cluster_representatives.faa` (4,992 sequences) was built against the pre-fix tier definitions and marked STALE there — the "no direct evidence" tiers it sampled from collapsed to 27 genomes total after the 2026-09-22 phaC fix, so almost none of those 4,992 sequences still correspond to anything genuinely uncertain about this dataset. Replaced with a 605-sequence, hand-picked set (`structure_prediction/build_uncertain_set_v2.py`) built from five sources, each tied to a specific open question raised in §9.1–9.5 rather than a broad generic sample:

1. **Modicisalibacter zincidurans** — all 10 distinct phaC target_ids across all 6 sister genomes (§9.5). Includes the paralog confidently phaC by reference identity but structurally atypical on every TIGRFAM class HMM (738aa) — exactly the case a folded structure can help resolve where sequence HMMs did not.
2. **Desulfoluna (CARD22-1 study)** — all 8 distinct target_ids across both CARD22-1 genomes (§9.4), including the two phaC/phaZ-ambiguous copies (708aa/736aa).
3. **"Unknown HK1"** — all 330 distinct target_ids across all 167 phaC-positive genomes of this species (§9.5's runner-up candidate, still worth resolving structurally given its size and sponge-symbiont prevalence).
4. **The 26 distinct targets behind §3's two smallest evidence tiers** ("No HMM/triad, ≥5 other PHA genes" + "1-4 other PHA genes", 27 genomes total) — pathway-context evidence only, zero direct sequence evidence. Small enough now to fold every member rather than sample.
5. **273 targets dataset-wide with <50% identity to their nearest non-self phaC** in the all-vs-all self-search (264 with a resolved hit below 50%, plus 9 with no self-hit at all even at the loose e-value cutoff used — the most extreme form of divergent). Same self-search table and re-filtering discipline as §7's/§9's divergent35 table, at 50% instead of 35% and applied per-target rather than one representative per genome, since the goal is folding specific proteins, not a genome-level count.

6 targets are shared across more than one source (mostly divergent-and-HK1 or divergent-and-no-support overlaps) — real convergent evidence, not double-counting, since the FASTA and manifest both dedupe to one row per target_id (`uncertain_set_v2_provenance.tsv` records every source that flagged each one).

**Length filter, applied deliberately unevenly.** The project's usual 150-700aa fragment filter is applied to sources 4-5 (where it serves its original purpose of excluding likely-unfoldable fragments from a generic scan) but *not* to sources 1-3, which are hand-picked, already-investigated candidates — 3 of them (the CARD22-1 708aa/736aa pair, the Modicisalibacter 738aa paralog) are over 700aa specifically because their unusual length is part of why they are worth a fold, and the 150aa floor is still applied everywhere (a fold from under 150 residues isn't structurally interpretable regardless of how the candidate was picked). Final set: 152-741aa, median 475aa, 7 sequences over 700aa kept on purpose.

`structure_prediction/fold_manifest.tsv`'s 428 `positive_control` and 1,875 `reference` rows (already built and not touched by this rebuild) are carried over unchanged; only its 4,992 `uncertain` rows were replaced with the new 605. `cluster/run_esmfold.sbatch`'s sizing guidance updated accordingly (try `N_BATCHES=6`, down from 40).

**Files:** `structure_prediction/build_uncertain_set_v2.py`; `structure_prediction/uncertain_cluster_representatives.faa` (605 seqs, rebuilt), `structure_prediction/fold_manifest.tsv` (rebuilt), `structure_prediction/uncertain_set_v2_provenance.tsv`.

### 9.7 First real structural evidence: ESMFold + Foldseek results for the §9.6 set

`structural_evidence_best_hit.tsv`, ESMFold-folded and Foldseek-searched against the 1,875-structure audited reference database on the cluster: **all 1,033 candidates (605 uncertain + 428 positive control) got a hit** — nothing fell through even at the loose `-e 10` search threshold. This is the first section in this document built from actual 3D structural comparison rather than sequence alone.

**A genuine bimodal split, exactly what §6 hoped to see before picking a cutoff.** Across the 605 uncertain-set candidates: 61.3% fold with qtmscore ≥0.85 (as confident as the positive controls — uncertain-set median qtmscore is actually 0.890, slightly *above* the positive controls' 0.865, since this set is hand-picked and already-scrutinized rather than a random draw); a real low tail follows, 12.7% below qtmscore 0.5, 8.3% below 0.3 — genuinely doesn't resemble a phaC fold, not just sequence-ambiguous. No cutoff is formally adopted yet (still deliberate, per §6.3.5), but the shape of this split is the first real data to base one on.

**By provenance source** (mean qtmscore, % below 0.5 — see `structure_prediction/uncertain_set_v2_provenance.tsv` for the source assignments):

| Source | n | mean qtmscore | % below 0.5 |
|---|---|---|---|
| Modicisalibacter zincidurans | 10 | 0.942 | 0% |
| divergent_lt50pct (dataset-wide) | 260 | 0.821 | 5.0% |
| hk1 | 314 | 0.774 | 18.5% |
| CARD22-1 Desulfoluna | 8 | 0.695 | 25.0% |
| no_hmm_triad_support | 19 | 0.545 | 31.6% |

Every one of Modicisalibacter's 10 targets folds confidently — independent structural confirmation of §9.5's cross-genome sequence-conservation finding. The dataset-wide <50%-identity set mostly folds as real phaC too (95% above 0.5) — structure is more conserved than sequence for remote homologs, exactly the reason this check exists. The "pathway-context-only, zero direct sequence evidence" tier (§3's two smallest evidence tiers) is the weakest of the five — roughly a third of those genome-level calls do not hold up structurally either, the first real evidence on whether pathway-context alone was ever a trustworthy signal — a deeper look at this specific tier (including whether the folded structures show a resolvable catalytic triad, which needs the actual .pdb coordinates rather than just this summary table) is planned but not yet done.

**The exciting result: structural evidence resolves two open ambiguities from §9.4/§9.5, and they converge on the same distant reference.** Modicisalibacter's two phaC/phaZ-sequence-ambiguous paralogs both fold confidently (qtmscore 0.90, 0.96) and both hit the same reference, **Q5P962** (*Aromatoleum aromaticum* EbN1). Modicisalibacter's 738aa paralog — confident phaC by reference sequence identity but weak on every TIGRFAM class HMM in §9.5's live scoring — resolves decisively as real (qtmscore 0.97, structural %identity 68%), also against Q5P962: the sequence HMMs simply had no good profile for this divergent branch, but the fold confirms family membership. CARD22-1's 736aa ambiguous copy (§9.4) also hits Q5P962 (qtmscore 0.91). Q5P962 is independently the single most-recurring best-hit across the *entire* 605-candidate set (22 hits, more than any other reference) — this is not two coincidences, it looks like a real, previously HMM-invisible divergent phaC/phaZ-superfamily branch recurring across unrelated genera.

**Checked Q5P962 itself directly — legitimate but not gold-standard, worth holding with the right amount of confidence.** Not on the excluded-reference list; passed this project's own InterPro re-audit (`figures/phac_reference_query_audit_annotated.tsv`: classified `ON_TARGET-phaC_named`, confirmed positive IPR051321 marker, not `WRONG_GENE`); recruits 1,711 targets project-wide across Pseudomonadota (1,530), **Desulfobacterota (137 — directly explains the CARD22-1/Desulfoluna connection, same phylum)**, and Myxococcota (16), at a 96.8% "clean genome" rate in that audit. It is a real, broadly-useful, already-vetted reference, not a fluke. But: UniProt lists it as `protein_existence: 4 (Predicted)` — the lowest UniProt evidence tier — unreviewed (TrEMBL), with an annotation score of only 1.0/5, and its sole literature citation (PMID 15551059, Rabus et al. 2005, *Archives of Microbiology*) is the *Aromatoleum aromaticum* EbN1 whole-genome-sequencing announcement, not a dedicated biochemical study of this gene — its "phaC/phbC" identity comes entirely from that paper's automated homology-based genome annotation, never experimentally tested since. At 809aa it is also notably longer than this project's typical ~560-600aa reference (`cluster95_size=1` — a singleton, no near-duplicate reference exists for it), which plausibly explains both why sequence-based methods (mmseqs, length-calibrated HMMs) struggle with anything resembling it and why several unrelated genera's most divergent, hardest-to-classify copies converge on it structurally. Read "hits Q5P962 with a high TM-score" as solid evidence of fold-level membership in the broader phaC/phaZ hydrolase superfamily — not as confirmation that Q5P962 itself is a catalytically active, experimentally-verified PHA synthase, since no one has ever tested that directly.

**Files:** `structural_evidence_best_hit.tsv` (scp'd from the cluster run, not yet a committed/tracked project output — see §9.8 for the comprehensive follow-on run this motivated).

### 9.8 Scaling up: structure prediction for (nearly) all verified phaC

§9.7's result — most candidates structurally resolve as real phaC even when sequence evidence was weak or ambiguous, and the ESMFold step itself ran fast enough on 1,033 structures to be worth doing at scale — motivated folding a much broader set, not just hand-picked candidates: a structural atlas comprehensive enough to support future figures (starting with the sequence-similarity-vs-structural-similarity plot planned next) without having to keep picking new subsets by hand.

**Input set** (`structure_prediction/build_all_phac_dedup_set.py` → `structure_prediction/all_phac_dedup_representatives.faa`, 15,880 sequences): starts from all 33,789 verified candidates, drops the same <150aa floor used throughout this project, then collapses near-duplicates — two targets merge if ≥95% identical AND ≥90% coverage on both sides (the same two-sided-coverage discipline mmseqs clustering itself uses), via a union-find graph built directly from the existing all-vs-all self-search (`catalytic_domain/selfsearch/hits.tsv`, re-filtered against the current bad-target list) rather than a fresh mmseqs run — no mmseqs2/CD-HIT binary is available in this environment. This collapsed 32,681 length-passing candidates into 15,880 representatives (4,054 redundancy clusters had >1 member; `structure_prediction/all_phac_dedup_clusters.tsv` records every collapsed member per representative so results can be mapped back to all of them, not just the representative, later). One deliberate under-estimate, not over-estimate: the self-search itself only recorded each query's top ~20 hits, so a rare near-duplicate ranked just outside that window would not get merged — the safer failure direction for a set meant to be comprehensive, since it means a handful of extra near-duplicates survive rather than genuinely distinct sequences getting wrongly collapsed. Unlike §9.6's two dataset-wide sources, no upper length bound is applied — this run is meant to be exhaustive, not filtered to "typical" lengths.

**Infrastructure**: `structure_prediction/run_foldseek_search.sh` (previously run directly on an interactive terminal — confirmed live to take noticeably longer than the ESMFold step, long enough to risk being killed by a dropped SSH connection) is now also available as `cluster/run_foldseek.sbatch`, a single (non-array) job — Foldseek's own search is already multi-threaded across the whole query set at once, unlike ESMFold's one-sequence-per-GPU-task model, so no array splitting is needed the way `run_esmfold.sbatch` needs it. `run_esmfold.sbatch`'s own sizing guidance now reflects that the uncertain/positive_control pair has actually been run end-to-end successfully (`N_BATCHES=6`/`4` confirmed working), including a real per-task timing data point (~10 minutes/task at ~101 seqs/task). For the new 15,880-sequence set, a naive proportional scale-up of that rate would call for `N_BATCHES=160` (keeping ~10min/task) — deliberately not used, since that many short-lived array tasks wastes scheduling overhead for no benefit. `N_BATCHES=20` is used instead, targeting ~1-2hr/task (~794 seqs/task, ~79 minutes at the same per-sequence rate) — comfortably under the 12-hour time limit even given this set's slightly longer tail (max 1024aa vs. 741aa before), not yet itself confirmed live.

Not yet run (as of first writing this section): this was the prepared input + infrastructure, not new results yet.

**Bug found and fixed 2026-09-26: the all_phac_dedup set was never registered where the downstream table-builder looks for it.** `build_all_phac_dedup_set.py` (above) builds the FASTA but — unlike `build_fold_inputs.py`, which wrote the original three sets' IDs into `structure_prediction/fold_manifest.tsv` — never added its own IDs there. `build_structural_evidence_table.py`'s `QUERY_SETS` was also a hardcoded `['uncertain', 'positive_control']` list, a second place the new set's name needed adding and didn't. Net effect, confirmed live on the cluster: running `build_structural_evidence_table.py` after the all_phac_dedup ESMFold+Foldseek steps produced exactly the same 1,033-row table as before (605 uncertain + 428 positive_control) — the new set's results, even once computed, would have been silently invisible to this table. Both gaps are fixed the same way, to stop this recurring a third time for whatever set gets added next: `structure_prediction/add_all_phac_dedup_to_manifest.py` registers all 15,880 all_phac_dedup IDs into `fold_manifest.tsv` (idempotent, run once already), and `build_structural_evidence_table.py`'s `QUERY_SETS` is now discovered directly from `fold_manifest.tsv`'s own distinct `set` values (everything except `reference`) instead of hardcoded. `run_foldseek_search.sh`'s own default `QUERY_SETS` was changed the same way, for direct/manual invocation; `cluster/run_foldseek.sbatch`'s default is deliberately left as the original two-set list (running all three sets, including the much larger all_phac_dedup, in one non-array job risks exceeding its 24-hour limit) — its own usage comment already documents submitting all_phac_dedup as a separate job (`--export=ALL,QUERY_SETS=all_phac_dedup`), which is still the right way to run it.

**Remaining step, on the cluster, not yet confirmed from here:** submit (if not already done) `sbatch --account=191001-364393 --export=ALL,QUERY_SETS=all_phac_dedup cluster/run_foldseek.sbatch` (after confirming `structure_prediction/esmfold_out/all_phac_dedup/` actually has .pdb files from the ESMFold array job), then re-run `build_structural_evidence_table.py` — it will now pick up all three sets automatically once `all_phac_dedup_vs_reference.tsv` exists.

**Files:** `structure_prediction/build_all_phac_dedup_set.py`; `structure_prediction/all_phac_dedup_representatives.faa` (15,880 seqs), `structure_prediction/all_phac_dedup_clusters.tsv`; `cluster/run_foldseek.sbatch` (new); `cluster/run_esmfold.sbatch` (sizing guidance updated).

### 9.9 Chord diagram: phaC paralogs across genomes (`figures/modicisalibacter_circos.png`)

A prototype for a genome-to-genome protein-similarity visualization, validated on a small, already-understood case before applying it to the larger HK1/CARD22-1 sets. Not a circular-genome plot — each sector is one *genome* (arranged around a circle), each dot is one of that genome's own phaC copies, and chords connect copies from *different* genomes that fall in the same 70%-identity paralog cluster; chord opacity/width scales with the exact pairwise %identity between the two specific proteins (computed directly with the same Biopython BLOSUM62 global-alignment method as §9.4/9.5, not read off the cluster threshold). Node color encodes paralog cluster.

**Case**: Modicisalibacter zincidurans's 6 genomes plus one representative genome each from the four outside genera §9.5's addendum found sharing its paralog clusters — Cobetia, Vreelandella, Halomonas, Marinobacter (highest-completeness/lowest-contamination genome per genus, each contributing its *full* phaC complement, not just the one target that connected it). 10 genomes, 31 protein instances (20 distinct sequences — several Modicisalibacter sister genomes share identical copies), 80 chords.

**What it shows directly, visually, that the text-only version of §9.5's addendum could not**: the Halomonadaceae-specific paralog (...602748, orange) and the broader cross-family paralog (...783925, teal) both fan out densely across nearly every sector, including into Cobetia/Vreelandella/Halomonas — real, extensive sharing, not a couple of isolated hits. The 738aa "structurally atypical" paralog (...753017, dark green) forms chords *only* among the 6 Modicisalibacter genomes — visually confirms it has no relatives in this outside set, matching §9.5's addendum finding that it was genus-restricted. The 98.8%-structural-identity paralog (...282509, maroon) appears as a single thin chord between just 2 of the 6 Modicisalibacter genomes (the only two that carry it) plus isolated unconnected dots elsewhere — visually distinguishes "rare within Modicisalibacter itself" from "absent outside it," two different things the aggregate cluster-membership counts alone did not separate as clearly.

**Same method is meant to extend to HK1 and CARD22-1 next** (piece 5 of the current multi-part request) — that is a materially bigger case (167 HK1 genomes, far more total copies), so this smaller prototype was built first specifically to catch layout/legibility problems (label rotation, legend placement, duplicate genome labels — all hit and fixed here) before scaling up.

**Files:** `figures/scripts/plot_modicisalibacter_circos.py`; `figures/modicisalibacter_circos.png`/`.pdf`, `figures/modicisalibacter_circos_nodes.tsv`.

### 9.10 HK1 and CARD22-1, revisited with real structural evidence (`figures/card22_desulfoluna_circos.png`, `figures/hk1_circos.png`)

§9.9's prototype was built to be extended to HK1 and CARD22-1 — the two multi-copy candidates flagged back in §9.3-9.5 before any structural evidence existed. With §9.7's ESMFold+Foldseek results in hand, the first step was to actually drop whatever scores below qtmscore<0.5 in `structural_evidence_best_hit.tsv` and see whether either candidate still looks like a genuine multi-copy case, or whether the extra copies were mostly the kind of low-confidence fold that turned out not to resemble phaC.

**Both remain genuinely multi-copy after filtering.** For CARD22-1's two focal genomes (§9.4), only 2 of their combined 14 targets score below 0.5 (one weak copy per genome), leaving 6/7 confirmed copies in each. For "Unknown HK1" (§9.5's runner-up, unnamed-species candidate), of the 167 phaC-positive genomes, 155 retain ≥1 structurally-confirmed copy, 87 retain ≥2, and 21 retain ≥3 (missing structural data — never part of the ESMFold run — is kept by default, not treated as a failure, same convention as `_circos_chart.py`'s `struct_qtm` handling in §9.9). The extra copies were not an artifact of unconfirmed structures; this is real multi-copy biology in both cases.

**CARD22-1/Desulfoluna** (`figures/scripts/plot_card22_desulfoluna_circos.py`): a direct cluster-membership check (mirroring §9.5's addendum method) found all 7 of the two focal genomes' 70%-clusters are Desulfoluna-only — no outside-genus sharing the way Modicisalibacter had. So instead of an outside genus, the diagram was extended to every *other* Desulfoluna genome sharing those clusters: 9 more turned up — 3 more CARD22-1 genomes (same Red Sea coral-tissue site, a second unnamed species "Desulfoluna sp022360815"), 4 PELI21-1 genomes (marine sediment, "Desulfoluna sp013619155", a third site entirely), and 2 NCBI RefSeq isolate references (*D. butyratoxydans*, *D. spongiiphila*) — 11 genomes total, 3 studies, 3 named/unnamed species. After the qtm≥0.5 filter (dropping 2 of 46 candidate targets; 34 more had no structural data and were kept by default), the rendered diagram has 11 genomes, 46 confirmed copies, 99 chords across 9 distinct paralog clusters — dense sharing across all three studies, not just within the original two genomes.

**HK1** (`figures/scripts/plot_hk1_circos.py`): far too large to show all 167 genomes legibly, so scoped to the 21 with ≥3 structurally-confirmed copies. Sectors are colored by habitat rather than by study, since the 21 split cleanly on that axis: 14 are sponge/coral symbionts (9 KELL22-1 + 3 PANK22-1, Porifera tissue; 2 LUOR22-1, *Geodia barretti* tissue; 1 TPAC, coral tissue) and 7 are free-living sediment MAGs (2 DONG22-1 + 1 SOGI22-1 + 1 CHAS20-1, marine sediment; 2 SILV23-1, freshwater lake sediment). After filtering (1 of 72 candidate targets dropped, 3 kept by default with no structural data), the diagram shows 21 genomes, 72 confirmed copies, 252 chords across 10 paralog clusters — and the layout makes an ecological pattern immediately visible that the text-only cluster-membership counts did not: the host-associated genomes form a dense, heavily-interconnected hairball sharing paralogs with each other, while the free-living sediment genomes are almost entirely disconnected from that hairball *and* from each other (the sediment sector shows only a handful of short chords, mostly within DONG22-1's own genomes). Paralog sharing in this lineage tracks host-association, not just phylogeny within the species.

**Bug fixed in `_circos_chart.py` while building these**: the title and subtitle used fixed y-positions tuned for a 2-line subtitle (§9.9's and CARD22-1's), which visibly collided with the title once HK1's subtitle grew to 3 lines. Both now shift apart proportionally to the subtitle's actual line count; the two already-published 2-line diagrams were re-rendered afterward and produced byte-identical output, confirming no regression.

**Files:** `figures/scripts/plot_card22_desulfoluna_circos.py`, `figures/scripts/plot_hk1_circos.py`; `figures/card22_desulfoluna_circos.png`/`.pdf`/`_nodes.tsv`, `figures/hk1_circos.png`/`.pdf`/`_nodes.tsv`.

**Rebuilt 2026-09-25, all three circos diagrams, with three changes.** (1) Filtered to triad-complete phaC only, on top of the existing qtmscore≥0.5 filter — a new hybrid check (`figures/scripts/_triad_filter.py`): structural geometry via `find_structural_triad.py` (tight ≤4.5Å, §9.12's threshold, canonical Cys or alternative Ser/Thr) where a folded PDB exists, falling back to the older alignment-column `triad_complete` flag where it doesn't (most circos-plotted targets have no PDB — coverage was only 10/20 for Modicisalibacter, 6/35 for CARD22-1, 69/72 for HK1). The structural check takes precedence over the alignment-column one where both are available, since §9.11 already found the latter wrong for at least one real case. Net effect: Modicisalibacter 20→16 targets, CARD22-1 35→26, HK1 72→62 — all genomes retained ≥1 target in every diagram. (2) Sector band colors switched from pastel to a more saturated palette (the earlier colors were hard to visually distinguish). (3) The genome(s) each figure is actually about now get a bold dark outline on their sector — CARD22-1's two deep-dive genomes, Modicisalibacter's structure-render representative (`ZHEN20-1_SAMN07748058_MAG_00000118`); HK1 has no single focal genome (its 21 were chosen by a ≥3-copy threshold, not one deep-dive pick) so none is outlined there. Modicisalibacter's circos also picked up the qtmscore filter for the first time in this pass — it predated `structural_evidence_best_hit.tsv` and had never had one.

### 9.11 Structure images: the catalytic triad, actually drawn on the fold (`figures/structures/triad_highlights/`)

With `PDB_files/` (2,108 ESMFold structures) available locally, the next step was to visualize the catalytic triad directly rather than only describing it in tables — a few copies from each of the three deep-dive genomes (§9.2 Legionella, §9.4 CARD22-1/Desulfoluna, §9.5 Modicisalibacter), plus a few of the most sequence-divergent validated candidates (`figures/phac_divergent35_validated.tsv`).

**A real gap found first: no script produces the triad's own sequence position.** The two existing structural audit tables (`figures/structural_no_hmm_triad_active_site_audit.tsv`, `_no_cys_alternative_triad_audit.tsv`, §9.7-era) already do a geometric Cys/Asp/His search from the folded structure, but the script that generated them is not present in this repo, and no other table records a target's triad as an actual 1-based residue position — the alignment-column tables (`catalytic_domain/phac_catalytic_triad.tsv`) only ever recorded True/False/the aligned character, never the target's own coordinate. Since rendering requires an actual residue number to draw sticks at, `catalytic_domain/find_structural_triad.py` reimplements the same idea fresh: scan the raw sequence for Cys (or, if none, Ser/Thr) inside a G-x-Nuc-x-G lipase-box-like motif (falling back to every occurrence if no motif match), then for every (nucleophile, Asp, His) combination measure the two hydrogen-bond distances that actually define a real triad (nucleophile-to-His, His-to-Asp) and keep the tightest. Sanity-checked directly against three targets independently marked `triad_complete=True` by the older alignment-column method: all three land at 2.4-3.4A on both legs — textbook catalytic-triad geometry, and visually obvious as three residues converging at the same point despite sitting 150-200 residues apart in the raw sequence (classic alpha/beta-hydrolase "nucleophile elbow" topology, each residue at the C-terminal end of its own beta-strand).

**Rendering** (`catalytic_domain/render_triad_structures.py`, PyMOL cartoon, AlphaFold-style four-band pLDDT coloring from the B-factor column, triad shown as labeled sticks): needed `pymol-open-source` from conda-forge specifically — the pip wheel is dynamically linked against a `libpng16.16.dylib` path from its original build machine that does not exist here (`ImportError: Library not loaded`), while `conda create -n pymol_env -c conda-forge pymol-open-source` pulls a self-consistent set of shared libraries and just works. Two more issues hit and fixed live: PyMOL's selection algebra has no `<=`/`>=` operator (raises `Selector-Error: Invalid Number`), so the pLDDT color bins are built from chained strict `<` cuts instead of compound ranges — the first compound-range attempt left visible stray-green gaps at residues sitting exactly on a bin boundary (ESMFold's B-factor pLDDT is rounded to 2dp, so exact 0.50/0.70/0.90 hits are common and matched none of the range rules); and full-structure-view labels were dropped entirely (three residue labels at that zoom level overlap into an unreadable smear) in favor of labeling only the separate zoomed active-site shot, where there is room.

**CARD22-1_SAMN24292811_MAG_00000010** (3 of its 7 copies rendered): the two officially Class-III-confirmed copies (`...041187880`, the phaE-phaC-phaJ operon member; `...041185910`, 91.1% identity to reference) both show the expected tight, motif-embedded triad. The third is the more interesting case — `...041184878`, one of the two 708/736aa copies §9.4 flagged `phaC?` for scoring higher against this genome's own phaZ candidates than its phaC references, and which the alignment-column method calls `triad_complete=False`. The geometric search finds a real, tight, motif-embedded triad in it anyway (Cys175/Asp335/His374, 3.19A/2.73A) — matching the quality of the two confirmed copies exactly. Read together with §9.4's own explanation for these two copies (they are long and divergent enough that hmmalign's glocal Viterbi algorithm tends to collapse divergent sequences into insert states, which the alignment-column check can't see past), this doesn't resolve the phaC-vs-phaZ identity question — phaZ shares the same fold and triad chemistry — but it does confirm this copy folds as a real, catalytically-intact enzyme of *some* kind, not a broken or vestigial gene.

**ZHEN20-1_SAMN07748058_MAG_00000118** (Modicisalibacter zincidurans representative, 3 of its 4 paralogs rendered): the Class-I-confirmed paralog, the pan-genome-universal phaC/phaZ-ambiguous paralog, and the 738aa "structurally atypical, weak HMM scores" paralog all show the *same* tight triad geometry (3.2A/2.5A, essentially identical across all three) — including the 738aa outlier that §9.5 flagged as scoring poorly on every class-specific HMM and having no Pfam PF07167 hit at all. Structurally, all three look like fully intact, real active sites regardless of how uncertain their sequence-level classification is.

**Divergent35** (3 rendered, from `figures/phac_divergent35_validated.tsv`, <35% identity to nearest reference, independently validated by HMM match and/or PHA-pathway gene context): `...218417001` (24.5% identity, the single most divergent HIGH-confidence candidate in the set) shows a canonical Cys triad. `...148739328` and `...033698400` (26.3%/26.4% identity, also HIGH-confidence, both `catalytic_cys_confirmed=False` — no cysteine anywhere in the sequence) both show a real, tight, motif-embedded **serine**-nucleophile triad instead — see §9.12 for the systematic version of this finding across the whole divergent35 set.

**Two "no triad found" contrast images**, from the `no_hmm_triad_support` population (§9.12): `...000013407` (zero cysteines) and `...098889079` (has a cysteine, but the geometric search's best-available combination puts it 11A from the nearest His) — both rendered to show visually what "no plausible triad" looks like: in the second case, the Cys sits on a completely different face of the fold from the His/Asp pair, obviously not converging the way a real triad's three residues do in every other structure rendered here.

**Legionella not yet included — blocked on data, not a decision.** Neither W1046 (`RSGB23-1_GCF-000500125-V1`) nor FDAARGOS_200 (`RSGB23-1_GCF-002082905-V2`)'s own target_ids have a folded PDB in `PDB_files/` (all 2,108 there trace to the uncertain/positive_control/all_phac_dedup/divergent35/no_hmm_triad_support sets — none of those cover this genus). `structure_prediction/legionella_top2_representatives.faa` (both genomes' 18 copies, from `figures/legionella_phac_top2_paralogs.tsv`) is prepared and ready; `cluster/run_esmfold.sbatch` now documents the one-line command to fold it (`N_BATCHES=1`, a single small job, expected to run in a couple of minutes at the confirmed ~5.9 sec/sequence rate). Once folded, the natural pair to render is W1046's one intact full-length copy (`...139013619`, triad_complete=True) against one of its short fragments (`...139227294`, 157aa, triad_complete=False) — the clearest possible visual of what a fragmented assembly does to a gene's active site, next to FDAARGOS_200's clean full-length copy (`...141984006`) for the good-assembly baseline.

**Files:** `catalytic_domain/find_structural_triad.py`, `catalytic_domain/render_triad_structures.py` (run under the `pymol_env` conda environment: `conda create -n pymol_env -c conda-forge pymol-open-source`); `figures/structures/triad_highlights/*_full.png`, `*_active_site.png` (11 targets × full + active-site views, minus the one zero-cysteine target with no triad to zoom on); `structure_prediction/legionella_top2_representatives.faa` (prepared, not yet folded).

### 9.12 Does the no-triad population have a real (or alternative) catalytic triad? (`figures/divergent35_triad_geometry.png`)

Piece 4 of the request following §9.7: now that real structural evidence exists, can any of the candidates that failed the alignment-column triad check actually find the canonical Cys-Asp-His triad structurally, or some new/alternative triad instead — or is the honest answer "no, and these probably aren't phaC"?

**The `no_hmm_triad_support` population (19 candidates, §9.6's uncertain-set source): the answer is clean and negative.** `figures/structural_no_hmm_triad_active_site_audit.tsv` already did the exhaustive geometric search (method reimplemented fresh as `find_structural_triad.py` since the original script is gone — see §9.11): **15/19 (79%) have zero cysteines anywhere in the sequence**, making the canonical mechanism structurally impossible outright; the other 4/19 have a Cys, but never inside the G-x-Cys-x-G motif context, and the best-available Cys/Asp/His combination geometrically found for each is 8-17A apart on the Cys-His leg — an order of magnitude looser than the 2.4-3.4A seen in every confirmed-real triad in this project. `figures/structural_no_cys_alternative_triad_audit.tsv` went a step further and checked all 15 no-cysteine candidates for an alternative Ser/Thr nucleophile instead: **0/15 plausible** — no tight geometry, no G-x-Nuc-x-G motif either. One more pattern worth noting: **12/19 (63%) of this population's best structural match is Q5P962** — the same UniProt-Predicted, unreviewed, genome-announcement-only reference already flagged in §9.7 as legitimate-but-not-gold-standard — and several of the 19 fall below the qtmscore≥0.5 structural-confidence bar used throughout this project (as low as 0.29-0.34). Read together, this specific population is very unlikely to be real, catalytically active phaC: no active site by any mechanism checked, structurally converging on one weakly-annotated reference, and several don't even clear the basic fold-confidence bar.

**The divergent35 population (independently validated candidates, <35% identity to nearest reference) tells a real, different story.** `catalytic_domain/audit_divergent35_structural_triad.py` ran the same geometric search (Cys first, then Ser/Thr) across all 59 divergent35 candidates with a folded PDB. Headline numbers: **21/59 (36%) show a "tight" triad** (both hydrogen-bond legs ≤4.5A, the same standard the confirmed-real structures in §9.11 all clear by a wide margin) — 6/6 of the HMM-confirmed-Cys candidates (expected, a validation check on the method itself), but also **15/53 (28%) of the candidates with no HMM-confirmed cysteine**, split between 3 where the geometric search found a real Cys triad the alignment-column method simply missed (same phenomenon as §9.11's CARD22-1 case) and **11 Ser + 1 Thr genuinely alternative-nucleophile triads**. This tracks independent confidence tightly: HIGH-confidence divergent35 candidates hit the tight bucket 92% of the time (11/12), vs. 20% (7/35) for MEDIUM and 25% (3/12) for LOW — two completely independent lines of evidence (HMM+pathway-context curation on one side, pure 3D geometric search on the other) agreeing closely is itself a meaningful cross-validation of both.

**This is not the same finding as the `no_hmm_triad_support` result above, and the two shouldn't be conflated.** The `no_hmm_triad_support` population has no independent (non-structural) support at all and structurally found nothing, canonical or alternative, in any of the 19. The divergent35 population is independently pre-validated (by HMM match and/or real PHA-pathway gene context) *before* the structural check runs, and a genuine minority of its no-Cys members show real, tight, motif-embedded serine-nucleophile geometry — biologically plausible, since Ser and Cys are the two nucleophiles the alpha/beta-hydrolase superfamily (which phaC belongs to) actually uses across its full membership; this isn't a mechanism invented for this dataset. The honest caveat: structural geometry alone is consistent with a real active site, not proof of one — confirming this needs either a biochemical assay or a closer literature/homology check for known Ser-nucleophile PHA-synthase relatives, neither done here.

**Files:** `catalytic_domain/find_structural_triad.py`, `catalytic_domain/audit_divergent35_structural_triad.py`; `figures/divergent35_structural_triad_audit.tsv` (59 candidates); `figures/scripts/plot_divergent35_triad_geometry.py`; `figures/divergent35_triad_geometry.png`/`.pdf`.

### 9.13 The comprehensive structural atlas, run: sequence identity vs. structural confirmation (`figures/seq_vs_structure_hero_sized.png`)

§9.8 built the infrastructure and flagged the run itself as not yet done; it has now completed on the cluster (a real, separate `QUERY_SETS=all_phac_dedup` Foldseek job, per §9.8's own fix note) and been pulled back — `structural_evidence_best_hit.tsv` now carries all three sets, 16,913 rows total (15,880 all_phac_dedup + 605 uncertain + 428 positive_control), not just the original 1,033.

**Headline: 94.7% of the whole comprehensive atlas (15,867 of 15,880 representatives, 13 dropped by current QC) folds as real phaC (qTM-score ≥ 50%) — 72.7% at the confident ≥85% level — even though this set was deliberately built to be exhaustive, not hand-picked for quality.** This is the same structural-confirmation story §9.7 first found on the smaller 1,033-candidate uncertain/positive_control set, now holding at 15x the scale.

**The hero figure** (`figures/seq_vs_structure_hero_sized.png`, `figures/scripts/plot_seq_vs_structure_hero.py` — a uniform-point-size variant was tried and dropped, the bubble-sized version reads the paralog-breadth story better): one point per representative, x = sequence identity to its best-matching reference, y = structural similarity to that same reference (qTM-score), size = genomes carrying that representative's paralog cluster (§5.6's metric), color = catalytic-triad completeness — "triad complete" vs. **"triad not resolved by sequence alignment"** (renamed from an earlier "incomplete" label to say precisely what the alignment-column check does and doesn't establish; full coverage across all 15,867, unlike §9.12's more accurate structural geometric check, which needs a locally-available folded PDB most of this comprehensive set doesn't have). The shape makes the point directly: the point cloud is densest at high qTM-score across almost the *entire* sequence-identity range, not just the high-identity right edge — structural confirmation does not require high sequence identity.

**A binned summary panel sits above the scatter, answering "as sequence identity falls, how often does structural support remain?" directly** rather than leaving the reader to eyeball it off 15,867 overlapping points: within each of 5 sequence-identity bins (<30%, 30-40%, 40-50%, 50-70%, ≥70%), % with qTM≥50% and % with qTM≥85%.

| Sequence identity | n | qTM≥50% | qTM≥85% |
|---|---|---|---|
| <30% | 1,043 | 95.9% | 10.4% |
| 30-40% | 946 | 86.3% | 41.9% |
| 40-50% | 1,797 | 89.0% | 61.9% |
| 50-70% | 6,298 | 95.7% | 78.3% |
| ≥70% | 5,783 | 96.5% | 86.1% |

**The confident threshold (qTM≥85%) shows the clean, expected relationship — it climbs steadily from 10.4% to 86.1% as sequence identity rises.** The looser structurally-real threshold (qTM≥50%) does *not* fall monotonically, though — it's actually highest in the <30% bin (95.9%), dips in the 30-50% range (86-89%), then climbs back up. Read plainly: qTM≥50% is forgiving enough to accept a lot of genuinely marginal folds in the low-identity range, so it doesn't discriminate sequence-identity effects as cleanly as the stricter confident threshold does — the ≥85% bar is the more informative one for this particular question.

**The "twilight zone" itself**, shaded on the scatter and broken out as its own bin above: of the 1,043 representatives with <30% sequence identity to any reference — the zone where sequence-alone search essentially can't distinguish real homology from noise — **108 (10.4%) are still structurally confident (qTM ≥ 85%)**. Real phaC that a sequence-only pipeline would have missed or badly under-ranked. (An in-plot callout stating this was tried and removed per direct request — the number lives in the bin panel and this write-up instead, in favor of a cleaner scatter.)

**Cross-tabulating triad status against structural confidence gives a cleaner 4-way picture than either signal alone:**
| | qTM ≥ 85% | 50% ≤ qTM < 85% | qTM < 50% |
|---|---|---|---|
| **Triad complete** | 61.7% (9,788) | 14.6% (2,310) | 0.8% (134) |
| **Triad not resolved by alignment** | 11.0% (1,741) | 7.5% (1,186) | 4.5% (708) |

Three-quarters of the dataset (76.3%) sits in the "everything agrees" cells (triad-complete + high/mid structural confidence). The **11.0% that are alignment-unresolved but structurally confident** is the same "alignment-column method misses real triads in divergent sequences" pattern §9.11/9.12 already found in specific cases (CARD22-1's 708aa copy, HK1's 711722) — now visible as a genuine population-scale effect, not just a couple of one-off exceptions. The **4.5% that are neither triad-resolved nor structurally confident** is the population most likely to include real non-phaC contamination, the same signature §9.12 found characterizes the `no_hmm_triad_support` set. The small **0.8% triad-complete-but-qTM<0.5** group (134 candidates) is a real, minor contradiction worth a closer look if anyone picks this figure back up, not investigated further here.

**Restyled 2026-09-29, colors only, no data/finding change: white background, punchier teal.** The original palette's teal (`#1E6E7A`) FAILED the dataviz-skill palette validator's chroma-floor check outright — "reads gray," 0.076 vs. the >=0.1 floor — and the warm cream background (`#FBFAF6`) plus a warm-beige twilight-zone wash compounded it into a genuinely muddy combination, confirmed by direct feedback that the figure was not "drawing the eye in." New teal (`#0D9488`) passes the validator cleanly paired with the existing orange (chroma, CVD separation, normal-vision floor, contrast all PASS); background is now pure white, matching this project's more recent figures; the twilight-zone wash is now a light neutral gray instead of warm beige.

**Files:** `figures/scripts/plot_seq_vs_structure_hero.py`; `figures/seq_vs_structure_hero_sized.png`/`.pdf`, `figures/seq_vs_structure_hero.tsv` (15,867 rows).

### 9.13 Do the six Desulfoluna phaC copies differ in the monomer they could accept? (`figures/phac_substrate_channel.png`, supplementary)

The six triad-complete copies of CARD22-1_SAMN24292811_MAG_00000010 (§9.4) split 3 class I / 3 class III by HMM, not all class I as a single-lineage expansion would suggest, and only the two compact copies (187468, 187880) clear a model's trusted cutoff. Since classes I, III and IV all take short-chain-length substrate and only class II takes medium-chain-length, class alone predicts the same monomer for all six. Substrate preference is actually set by the hydrophobic channel the acyl chain occupies beside the catalytic cysteine, so that channel was measured directly.

**What was measured.** Buried, solvent-free volume connected to the catalytic nucleophile, binned by distance from it. An extended acyl chain reaches roughly 1.25 Å per carbon, so 0–6 Å is the space a C3–C5 substrate occupies, 6–11 Å what C6–C8 needs, and 11–16 Å C9–C12. Connectivity to the active site is required, which matters: without it the outer shells count voids walled off from the substrate, and that changed one copy's outermost shell from 173 to 2 Å³.

**Calibration against enzymes of known preference.** A volume means nothing on its own, so the same measurement was run on solved synthases: *Cupriavidus necator* PhaC1 (5HZ2) and *Chromobacterium* sp. USM2 PhaC (5XAV), both strictly short-chain, and *Aeromonas caviae* PhaC (9KNK), which natively incorporates a C6 monomer. **The discriminator is hydrophobicity, not volume.** At 6–11 Å the C6-accepting enzyme reaches +2.39 mean Kyte–Doolittle while the two strictly short-chain enzymes fall to +0.74 and +0.50; their volumes are not nearly as separable.

| Protein | Known substrate | KD at 0–6 Å | KD at 6–11 Å |
|---|---|---:|---:|
| 9KNK *A. caviae* | scl + C6 | +1.30 | **+2.39** |
| 5HZ2 *C. necator* | scl only | +1.18 | +0.74 |
| 5XAV *Chromobacterium* | scl only | +0.83 | +0.50 |
| 187468 (380 aa, III) | — | +1.80 | **+1.57** |
| 187880 (372 aa, III) | — | +1.81 | **+1.29** |
| 184878 (708 aa, I) | — | +0.09 | +0.66 |
| 185226 (578 aa, I) | — | +1.10 | +0.50 |
| 185910 (577 aa, III) | — | +0.97 | +0.37 |
| 189118 (736 aa, I) | — | +0.56 | +0.24 |

**The copies are not equivalent.** The two compact class III copies sit between the strictly short-chain references and the C6-accepting one, while 189118 and 185910 sit at the strict end. 185910's channel also closes beyond 11 Å (2.1 Å³), a short-chain-specific geometry. So "all six prefer different monomers" is not supported, but "two of the six are built differently from the other four" is.

**Two controls behave correctly,** which is the evidence that the method measures the active site rather than any convenient void: copy 187467, which has no closed triad, and 5T6O, the C319A engineered mutant of the *Cupriavidus* enzyme with its catalytic cysteine removed, both return no connected channel at any distance. The method also recovers C319/D480/H508 for 5HZ2 — the canonical PhaC1 triad in P23608 numbering, the reference this document's own triad columns are defined against.

**Limits, stated because this is predicted structure.** All six copies are ESMFold models, apo, with modelled rather than observed side chains, so absolute volumes are soft and only the comparison across copies is meaningful; the references are crystal structures, which pack more tightly, so the comparison if anything flatters the models. 185910's model is pLDDT 64.3, the weakest of the set, so its channel closure is the least reliable number here and wants an AlphaFold re-fold. Each protein is a single conformer.

**Docking was attempted and is not reported.** A chain-length series of (R)-3-hydroxyacyl-N-acetylcysteamine thioesters (C4–C12) was docked into all seven copies and the references with AutoDock Vina. It failed its own control: the two strictly short-chain reference enzymes differ from each other by 1.08 kcal/mol in their C4→C8 shift, more than the 0.32 kcal/mol by which the C6-accepting enzyme leads the nearer of them, so the readout does not separate enzymes whose preference is known. The scripts and scores are retained (`structure_prediction/docking/`) but no conclusion is drawn from them.

**Files:** `structure_prediction/analyze_phac_substrate_pocket.py`, `anchor_phac_pocket_to_experiment.py`, `phac_substrate_pocket.tsv`, `phac_pocket_vs_experiment.tsv`, `reference_pdb/`; `figures/scripts/plot_phac_substrate_channel.py`; `figures/phac_substrate_channel.png`/`.pdf`.

## 10. Does phaC cluster identity pair with precursor route?

If a phaC synthase's substrate arrives via a different upstream pathway (FAS-linked vs. beta-oxidation-linked), that is a plausible source of real selective pressure on the synthase itself — a testable version of "the phaC structure should pair up with these proteins." `figures/scripts/plot_phac_cluster_vs_precursor_route.py` asks this directly: within a phaC_cluster0.7 cluster (70%-identity group), is %phaG elevated or depleted relative to baseline, after controlling for phylum?

**Rebuilt 2026-09-22 with a real bug fixed, and the fix mattered enormously — not just for the numbers, but for the strength of the finding.** This script had no reference-query filtering at all on either side of its raw NR100 cluster-membership join (found while re-examining it for this rebuild, the same class of bug as §7's) — meaning the "does this genome have exactly one phaC target_id" check was being evaluated against uncorrected data, which could make a genuinely single-copy genome look multi-copy (and wrongly excluded) or count a now-excluded target as if it were real. Fixed by filtering both sides against the current 219-accession bad-target list.

**Restricted to single-copy genomes only, and restricted further to genomes where two independent pipelines agree on that copy count** (§9's `n_phaC==1` vs. exactly one surviving target_id in the corrected NR100 join). With the filtering bug fixed, the analysis set is now **17,398 genomes (55.3% of all phaC-positive genomes)** — up sharply from a broken intermediate run of just 3,375 genomes, and actually a *larger share* of the dataset than the pre-fix version of this analysis achieved (35.3%), because the bug had been artificially inflating the pipeline-disagreement count throughout. Baseline %phaG in this restricted set is 3.90%.

**The pairing signal came through far more strongly once the genomes that belonged in this analysis were actually included.** Of 98 clusters with ≥30 single-copy genomes (up from 131 in the pre-fix run, on a very different and now-correct genome pool), phylum-controlled CMH finds **15 significantly elevated for phaG and 19 significantly depleted** (p<0.05) — roughly 3× as many significant elevated hits as before. The top result is dramatic: cluster `...035112905` (34 genomes, 100% Pseudomonadota) is **79.4% phaG-positive** — against a Pseudomonadota-wide baseline around 5-6% (§8) — a **93.7× phylum-controlled odds ratio (p=1.0×10⁻¹⁰⁸)**, nearly triple the strongest odds ratio found in the pre-fix run. Several more large, strong hits follow: cluster `...070874498` (142 genomes, 96.5% Pseudomonadota) at 38.0% phaG (OR 14.9, p=1.8×10⁻⁸³), `...244652500` (45 genomes, 100% Pseudomonadota) at 28.9% (OR 9.6, p=7.3×10⁻¹⁷), and `...242079509` (39 genomes, 100% Pseudomonadota) at 28.2% (OR 9.2, p=4.4×10⁻¹⁴). This is now a considerably more convincing version of the pairing hypothesis than the pre-fix result: specific phaC sequence variants are disproportionately associated with the FAS-linked route *within their own phylum*, across more clusters, with stronger effect sizes, once the analysis was actually run on the genomes it was supposed to include. Full results, every qualifying cluster, in `figures/phac_cluster_precursor_route_all_clusters.tsv`.

**Caveat on scope:** this is a real finding about the 55.3% of phaC-positive genomes where pairing is unambiguous, not a claim about the whole dataset — the remaining genomes (multi-copy, or with pipeline disagreement) are structurally excluded from this specific question, not because anything is wrong with them.

**Files:** `figures/scripts/plot_phac_cluster_vs_precursor_route.py`; `figures/phac_cluster_vs_precursor_route.png`/`.pdf`, `figures/phac_cluster_precursor_route_all_clusters.tsv`.

## 11. Resolved: the rank-abundance/rarefaction genome-count bug flagged here is fixed

This section previously flagged that §7's `target_id → genome` join undercounted the genome universe (a plain dict silently keeping only the last genome per target_id, when the true relationship is one-to-many). **Fixed as part of the 2026-09-22 rebuild — see §7, which was also missing bad-query filtering entirely and has been corrected on both counts.** Kept this section as a pointer rather than deleting it outright, so the historical record of what was found and when stays intact.

## 12. Brief taxon-query notes

### 12.1 Nitrifier / sulfur / methane / cyanobacteria marker genera vs. QC-passing phaC

Quick taxon query against current QC-passing phaC (`phaC_all_genomes_from_nr100_clusters.tsv`, filtered with `_phac_qc.load_bad_targets()`), using strict GTDB genus/species matches and the genome-level triad criterion from `plot_phac_triad_hmm_pathway_groups.py`.

| group | phaC target assignments | genomes | triad-complete target assignments |
|---|---:|---:|---:|
| Nitrosococcus | 0 | 0 | 0 |
| Nitrosomonas | 0 | 0 | 0 |
| Nitrospira | 0 | 0 | 0 |
| Scalindua | 1 | 1 | 1 |
| Mariprofundus/Ghiorsea | 0 | 0 | 0 |
| Hydrogenovibrio | 0 | 0 | 0 |
| Sulfurimonas/Sulfurovum | 0 | 0 | 0 |
| Thioglobus/SUP05 | 47 | 45 | 41 |
| Thiomicrorhabdus/Thiomicrospira | 0 | 0 | 0 |
| Methyloprofundus/Methylomarinum | 0 | 0 | 0 |
| Nitrococcus | 2 | 1 | 2 |
| Methylocystis/Methylosinus | 34 | 20 | 26 |
| Nautilia/Aquifex | 0 | 0 | 0 |
| Prochlorococcus/Synechococcus/Trichodesmium | 4 | 3 | 1 |

Important interpretation note: several apparent phaC annotations in Nitrosomonas/Nitrospira/Hydrogenovibrio/Sulfurimonas/Sulfurovum exist in older metadata tables, but their target IDs are now in the bad-target exclusion set, so they should not be counted as current QC-passing phaC.

### 12.2 Thioglobus/SUP05 phaC-positive genomes

The 45 QC-passing Thioglobus/SUP05 genomes are mostly `Pseudothioglobus`, not one literal `Thioglobus` species: 40 `Pseudothioglobus`, 4 `Thioglobus_B`, 1 `Thioglobus_A`.

| GTDB lineage | genomes | phaC target assignments | triad-complete assignments | dominant phaC cluster/targets |
|---|---:|---:|---:|---|
| `Pseudothioglobus sp002711905` | 11 | 11 | 11 | one target, `...137005`; cluster `...537294` |
| `Pseudothioglobus sp029247465` | 13 | 13 | 12 | mostly `...163037`; cluster `...537294` |
| `Pseudothioglobus sp902513495` | 8 | 8 | 8 | mostly `...512177`; cluster `...537294` |
| `Pseudothioglobus sp913047325` | 1 | 2 | 1 | two singleton clusters |
| unknown `Pseudothioglobus` | 7 | 8 | 4 | mixed; clusters `...537294` and `...647879` |
| `Thioglobus_A sp028228555` | 1 | 1 | 1 | singleton cluster `...861068` |
| `Thioglobus_B perditus` | 1 | 1 | 1 | cluster `...647879` |
| unknown `Thioglobus_B` | 3 | 3 | 3 | cluster `...537294` |

Conclusion: this is not a single species/subclade only. It is concentrated in `Pseudothioglobus`, but spans several Thioglobaceae/SUP05 branches (`Pseudothioglobus`, `Thioglobus_A`, `Thioglobus_B`). At the phaC level, however, most assignments collapse into one dominant 70%-identity cluster (`...537294`; 10 NR100 target IDs, 40/47 assignments), consistent with a broadly shared/ancestral Thioglobaceae-like phaC plus a few smaller lineage-specific clusters.

Ecological subclade framing: `Thioglobus_A` is the chemoautotrophic branch; `Thioglobus_B`/`Thioglobus` sensu stricto is mixotrophic; `Pseudothioglobus` is mixotrophic-to-heterotrophic. The phaC-positive set is dominated by `Pseudothioglobus`, but the small sulfur-oxidizing/CO2-fixing-relevant Thioglobus branches are present and all are triad-complete in this query.

| ecological subclade | genomes | phaC target assignments | triad-complete assignments |
|---|---:|---:|---:|
| `Thioglobus_A` chemoautotrophic | 1 | 1 | 1 |
| `Thioglobus_B` / `Thioglobus` sensu stricto, mixotrophic | 4 | 4 | 4 |
| `Pseudothioglobus`, mixotrophic-to-heterotrophic | 40 | 42 | 36 |

**Files:** `figures/metabolic_marker_genera_phac_genome_level_triad_summary.tsv`, `figures/thioglobus_sup05_phac_taxonomic_summary.tsv`, `figures/thioglobus_sup05_phac_taxonomic_breakdown.tsv`.

### 12.3 Thioglobus/SUP05 phaC-positive genomes: OMDB KEGG carbon/sulfur markers

Queried the existing OMDB per-genome KEGG files for the 45 QC-passing Thioglobus/SUP05 phaC-positive genomes; no new sequence search. Marker set for documentation/figures: CBB carbon fixation (`cbbM/rbcL`, `prk`) plus `rbcS` when called; sulfide oxidation (`sqr`, `fccA/fccB`); thiosulfate oxidation core (`soxXABYZ`); SoxCD tracked separately but not required for SUP05; reverse-Dsr/APR/SAT not yet queried in this first pass.

Genome completeness is mixed but mostly usable: overall mean 79.7%, median 84.3%, range 50.7-100.0%. `Thioglobus_A/B` genomes are high-completeness (mean 91.7-95.8%); `Pseudothioglobus` is more variable (mean 77.8%, minimum 50.7%), so marker absence in the lower-completeness Pseudothioglobus MAGs should be interpreted carefully.

| ecological subclade | genomes | mean completeness | full `rbcLS+prk` | `rbcL/cbbM` | `rbcS` | `prk` | `sqr` | `fccAB` | core `soxXABYZ` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Pseudothioglobus` mixotrophic-to-heterotrophic | 40 | 77.8% | 5 | 31 | 7 | 24 | 0 | 0 | 0 |
| `Thioglobus_A` chemoautotrophic | 1 | 91.7% | 0 | 1 | 0 | 1 | 1 | 0 | 0 |
| `Thioglobus_B` / `Thioglobus` sensu stricto mixotrophic | 4 | 95.8% | 0 | 0 | 0 | 0 | 4 | 0 | 0 |

Species-level readout: the 5 genomes with complete `rbcL+rbcS+prk` are all in `Pseudothioglobus sp002711905` (5/11 genomes; mean completeness 83.0%). `Thioglobus_A sp028228555` has `rbcL+prk+sqr` plus partial SOX (`soxA/B/Y/Z`, no called `soxX`). `Thioglobus_B` genomes have `sqr` and partial SOX (`soxX/A` in 4/4, `soxY/Z` in 3/4), but no called `soxB`, so they do not meet the core `soxXABYZ` criterion. OMDB KEGG calls do **not** recover `fccAB`, `soxC`, or `soxD` in any of the 45. This argues for heterogeneous CO2-fixation and sulfur-oxidation potential among phaC-positive SUP05/Thioglobaceae, with the caveat that absences are from OMDB KEGG calls and should be checked with targeted HMM/search if they become central.

**Files:** `figures/scripts/query_thioglobus_sup05_kegg_markers.py`; `figures/thioglobus_sup05_kegg_marker_presence.tsv`, `figures/thioglobus_sup05_kegg_marker_hits.tsv`, `figures/thioglobus_sup05_kegg_marker_summary_by_subclade.tsv`, `figures/thioglobus_sup05_kegg_marker_summary_by_species.tsv`.

### 12.4 Reannotation inputs for the 5 CBB-positive `Pseudothioglobus sp002711905` genomes

To avoid relying only on OMDB's precomputed KEGG calls, exported the 5 genomes with complete OMDB-called `rbcL+rbcS+prk` for independent KOfamScan/METABOLIC reruns. All 5 are `Pseudothioglobus sp002711905`, 85.5-87.8% complete, with 0.0-1.7% contamination. Protein FASTAs contain 1,385-1,467 proteins each, 7,161 proteins total, and all protein IDs are unique.

Prepared inputs: protein FASTAs for KOfamScan and genome FASTAs for METABOLIC-G. Cluster runners are present but not run locally because KOfamScan/METABOLIC databases/tools are not installed here.

**Files:** `thioglobus5_reannotation/thioglobus5_manifest.tsv`, `thioglobus5_reannotation/proteins/*.faa`, `thioglobus5_reannotation/genomes/*.fasta`, `thioglobus5_reannotation/thioglobus5_combined.faa`; `figures/scripts/export_thioglobus5_reannotation_inputs.py`, `cluster/run_thioglobus5_kofamscan.sbatch`, `cluster/run_thioglobus5_metabolic.sbatch`, `figures/scripts/summarize_thioglobus5_kofam.py`.

### 12.5 Other PHA-context genes in selected triad-complete taxa

Checked exact-genome PHA context fields for the 5 CBB-positive `Pseudothioglobus` genomes and for triad-complete hits in `Scalindua`, `Nitrococcus`, `Methylocystis/Methylosinus`, and `Prochlorococcus/Synechococcus/Trichodesmium`. Important caveat: target IDs are NR100 representatives, so context was only counted when available for the exact genome; otherwise left as not documented rather than borrowing context from another genome sharing the same representative.

| group | triad-complete genomes | exact-genome context documented | genomes with other pha genes | genomes with `phaA+phaB` | other pha genes seen |
|---|---:|---:|---:|---:|---|
| Thioglobus5 CBB-positive | 5 | 5 | 5 | 5 | `phaA,phaB,phaD,phaE,phaF,phaP,phaR_regulator,phaZ` |
| `Methylocystis/Methylosinus` | 19 | 5 | 5 | 5 | `phaA,phaB,phaD,phaF,phaJ,phaP,phaR_regulator,phaY,phaZ` |
| `Prochlorococcus/Synechococcus/Trichodesmium` | 1 | 1 | 1 | 0 | `phaB,phaZ` |
| `Scalindua` | 1 | 1 | 1 | 0 | `phaB,phaE,phaF,phaG,phaZ` |
| `Nitrococcus` | 1 | 0 | not documented | not documented | not documented |

Correction/note: `BEMA21-1_SAMN15000289_MAG_00000040` (`Scalindua sp913055705`) does have a triad-complete phaC target (`...13537294`) plus exact-genome PHA context including `phaE`; that same triad-complete target also appears in the phaZ-family search (`phaC/phaZ` ambiguity/evidence), so the practical shorthand is `phaC+phaE+phaZ` present, with additional lower-confidence/context hits `phaB,phaF,phaG`.

**Files:** `figures/selected_taxa_triad_complete_other_pha_genes.tsv`.

### 12.6 Scalindua/Pseudothioglobus genome quality, and a Methylocystis/Methylosinus methanotrophy-marker check

Follow-up on two threads from §12.1/12.5, done independently from primary tables (`genome_family_matrix.tsv`, `phaC_unique_targets_with_metadata.tsv`, `_phac_qc.load_bad_targets()`, `phac_catalytic_triad.tsv`, `phaC_cluster0.7_cluster.tsv`) rather than reusing §12's own aggregate files, per this project's standing convention of re-deriving rather than trusting another pass's summary numbers wholesale — worth noting since this specific pass independently reproduced §12.1's Methylocystis/Methylosinus tally exactly (34 targets / 20 genomes / 26 triad-complete / 19 genomes-with-triad-complete), which is a genuine cross-check, not a restatement.

**Scalindua: genus-wide, this does not look like a promising PHA producer — and its one phaC hit is itself compromised.** Across all 108 Scalindua genomes, exactly one (`BEMA21-1_SAMN15000289_MAG_00000040`) has phaC. The other 107 carry only fragments of the pathway, mostly `phaB` alone (47/107) or `phaA+phaB` (34/107), never more than 3 families (`phaA+phaB+phaJ`, 6 genomes) — a single, individually-weak family match is not pathway-level evidence, so the genus as a whole shows no real signal.

The one phaC hit itself: `...13537294` (triad-complete, QC-passing, 64.6% identity to its reference — the confident part) is 100%-identical at the amino-acid level (mmseqs `easy-cluster` clustering throughout this project, including `phaC_cluster0.7`, runs on translated protein FASTA, not DNA — see `cluster/run_omdb_cluster_sequences.sbatch`) to a copy independently carried by `GLAS15-1_SAMN02905564_MAG_00000008` (`Pseudothioglobus`, a different phylum entirely). Both genomes are small, fragmented, low-completeness MAGs (Scalindua: 64.8%/0.0% completeness/contamination, 966kb, 239 scaffolds; Pseudothioglobus: 54.9%/**8.45%** completeness/contamination — CheckM puts contamination at 11.3%, above this project's own `likely_artifact` gate, §9.3) — but they come from different, independent studies (BioProjects PRJNA634212 vs. PRJNA254808, different publications, years apart), which rules out the simplest explanation (within-sample MAG binning cross-contamination). What it doesn't rule out: both samples are from the same regional system (267km apart, both Eastern Tropical North Pacific OMZ off Mexico) — not global coincidence. Within this phaC's own 70%-identity cluster (38 genomes, 17 distinct 100%-identity variants, otherwise near-entirely Pseudothioglobus/SUP05), this Scalindua pairing is one of only two cross-genus 100%-identity matches, and the smallest (2 genomes, tied for rarest). The other cross-genus pair in the same cluster is 0km apart — literally the same sample/study — showing that when binning artifact *can* explain a cross-genus match in this cluster, it does; ours is the one case where it structurally can't.

**Verdict:** 100% amino-acid identity across two different phyla is unusually high for a genuine ancient HGT event that has had time to diverge under independent vertical inheritance — the regional co-location makes some kind of real cross-organism connection (recent transfer, or a shared environmental/processing source) more plausible than pure chance, but the options remaining (recent real HGT vs. some subtler cross-study artifact) aren't distinguishable with the data on hand. Practical takeaway: treat this specific phaC copy's identity as less certain than its triad-complete/QC-passing tags alone suggest, and don't count it as clean, independent evidence of native Scalindua PHA synthesis. Combined with the rest of the genus showing no real signal, Scalindua is not a promising lead — deprioritized for now.

Full per-family gene detail for `BEMA21-1_SAMN15000289_MAG_00000040` (the one Scalindua phaC hit): besides phaC, one real, separate `phaE` hit (`...537168`, 31.8% identity) — a second `phaE`-matching target (`...537293`, 43.7%) is more likely this same gene's paralog/neighbor than a fabricated hit, but was excluded from the phaC QC set for scoring against a bad phaC reference, consistent with it being genuinely phaE rather than phaC. Weak single hits on `phaB` (42.3%), `phaF` (30.7%), `phaG` (37.6%) — all well below phaC's 64.6%, none confirmed further. No `phaA`, `phaJ`, `phaP`, `phaI`, or `phaR` at all. (Earlier read of this genome as "phaC+phaE+phaZ" was wrong: the phaZ match is the *same target_id* as phaC, 25.3% identity — the well-established phaC/phaZ fold-ambiguity this project has flagged elsewhere, §9.4/9.5 — not a second, separate depolymerase gene. Also worth noting generally: phaJ alone can supply phaC's precursor via the beta-oxidation route without phaA/phaB, so their absence alone never implies "no precursor supply" — this genome has neither phaJ nor phaA/phaB, only a weak phaG hit, so precursor supply here specifically is genuinely thin, not just unconventional.)

**Methylocystis/Methylosinus: independently rebuilt breakdown, plus a methane-oxidation marker check §12.1/12.3 never ran for this group.** Per-genome detail (`figures/scripts/build_methylocystis_phac_breakdown.py`): 20 phaC-positive genomes, 34 QC-passing target-assignment rows, 26 triad-complete (alignment-column), 19 genomes with >=1 triad-complete target — reproduces §12.1 exactly. Structural (PDB-based) confirmation is only available for 1/33 distinct targets (this genus pair was never part of any structure-prediction input set), but that one target is triad-complete both structurally and by alignment, consistent with the rest.

Queried OMDB's own precomputed KEGG calls for methane-oxidation markers (`figures/scripts/query_methylocystis_methanotrophy_markers.py`; `pmoABC` particulate methane monooxygenase, `mmoXYZBCD` soluble methane monooxygenase, `mxaF`/`xoxF` methanol dehydrogenase) across all 20 genomes:

| | count |
|---|---:|
| genomes with >=1 methanotrophy marker | 18/20 |
| genomes with the full `pmoABC` core | 9/20 |
| genomes with the full `mmoXYZ` core | 4/20 |
| genomes confirmed NCBI RefSeq isolates (`is_mag=False`), not MAGs | 6/20 |

**6 of the 20 genomes are genuine cultured isolate references, not MAGs** — 100% complete, 4.2-5.0 Mb genome size, including `Methylosinus trichosporium` (the classic OB3b reference strain). **4 of those 6 carry the complete dual `pmoABC` + `mmoXYZBCD` system** plus `mxaF`/`xoxF`, textbook Type II methanotroph machinery with zero MAG-quality ambiguity, all 4 also triad-complete for phaC. The one genome that failed *both* the marker check and the triad check (`MCIN21-1_SAMEA7319886_MAG_00000002`) is also the lowest-completeness genome in the set (59.15%) — consistent with a real methanotroph whose genome is simply too fragmented to have recovered the relevant regions, not a genuine negative. No phaG or phaE detected anywhere in either genus, consistent with a Class I (not Class III) synthase, matching known Type II methanotroph biology (a well-documented classic PHB-producing lineage).

**Files:** `figures/scripts/query_scalindua_pseudothioglobus_genome_quality.py`, `figures/scalindua_pseudothioglobus_genome_quality.tsv`; `figures/scripts/query_scalindua_pseudothioglobus_cluster_detail.py`, `figures/scalindua_pseudothioglobus_cluster_variants.tsv`, `figures/scalindua_bema21_other_pha_genes.tsv`; `figures/scripts/build_methylocystis_phac_breakdown.py`, `figures/methylocystis_phac_taxonomic_breakdown.tsv`; `figures/scripts/query_methylocystis_methanotrophy_markers.py`, `figures/methylocystis_methanotrophy_marker_presence.tsv`, `figures/methylocystis_methanotrophy_marker_hits.tsv`.

### 12.7 Direct KOfam marker check for the 5 CBB-positive `Pseudothioglobus`

Cluster-side direct `hmmsearch` against the installed KOfam profiles completed for the 5 `Pseudothioglobus sp002711905` genomes from §12.4. This was a fallback around `exec_annotation`/Ruby issues and uses KOfam `ko_list` thresholds directly. It confirms very strong `cbbM/rbcL` (K01601) and `rbcS` (K01602) hits in all 5 genomes, but does **not** confirm `prk` (K00855): weak raw K00855 hits exist, but none pass the curated KOfam threshold. Therefore the earlier OMDB-precomputed `rbcL+rbcS+prk` call should be treated as provisional until `prk` is checked manually or with a second annotator.

Sulfur markers from direct KOfam: all 5 have `aprB` and `sat`, 4/5 have `aprA`, and all 5 have a K11179/`dsrC`-row hit; no `dsrA/B/E/F/H` passed threshold, so this does not support a complete reverse-Dsr module. Important caveat: this KOfam database release lacks HMM profiles for the target `sqr`, `fccA/fccB`, and `soxXABYZCD` KOs, so those genes are not evaluable by this direct KOfam scan rather than absent.

**Files:** `figures/thioglobus5_kofam_marker_summary.tsv`, `figures/thioglobus5_kofam_marker_hits.tsv`, `figures/thioglobus5_kofam_marker_missing_profiles.tsv`, `thioglobus5_reannotation/kofam_marker_direct/*/K*.hmmsearch.txt`.

### 12.8 CAChE seagrass/marsh isolates (Florida) vs. phaC-positive relatives in the atlas

Taxonomy-only lookup of 13 cultured isolates (`data/CAChE_seagrass_isolates.csv`, from the `Culturing` tab of `CAChE_seagrass_results.xlsx`) against the atlas, to pick candidates for experimental work. These are relatives matched by GTDB name, not the isolates themselves — whether a given isolate carries phaC needs its own genome searched.

| Isolate(s) | Taxon | Match level | phaC-positive / genomes in atlas |
|---|---|---|---|
| W2, W6, W7 | *Vibrio campbellii* | species | 36 / 46 |
| W12 | *Vibrio caribbeanicus* | species | 5 / 7 |
| W10 | *Niallia* (isolate is sp001076885, not in atlas) | genus | 6 / 6 |
| Y4 | *Roseovarius* | genus | 161 / 173 |
| T3 (16S only) | *Vreelandella* | genus | 304 / 352 |
| T5 (16S only) | *Sulfitobacter* | genus | 478 / 748 |
| T9 (16S only) | *Vibrio* | genus | 554 / 948 |
| S4 | *Hanstruepera* | genus | 0 / 4 |
| W8 | *Shouchella clausii* (only *S. oshimensis* in atlas) | genus | 0 / 1 |
| Luis, R9 | *Celerinatantimonas*, JBFOLQ01 | — | no genomes in atlas |

*Vibrio campbellii* is the strongest lead: a species-level match, most atlas genomes phaC-positive, and three isolates in hand.

**Files:** `data/CAChE_seagrass_isolates.csv`.

## 13. Search for missed synthases in PHA-rich, phaC-negative genomes

Question: are there genomes with a rich PHA pathway but no recognized phaC because the synthase has diverged beyond sequence/HMM detection? An earlier HMM pass on this exists (`phac_recovery/`, 13,622 untriaged domain hits in `candidate_phaC_hits.tsv`); this is a second, independent method using validated synthases as queries against whole proteomes.

- **Target genomes: 4,170**, phaC-negative with more than 5 other PHA families present (`phac_recovery/qualifying_genomes.txt`). The 7,826 in `phac_recovery/README.md` was stale — computed before the 2026-09-22 QC rebuild of `genome_family_matrix.tsv` and never regenerated. The older HMM candidate list was run against that stale 7,826-genome set.
- **Queries: 3,478 proteins** (`phac_recovery/build_novel_phac_query_set.py` → `novel_phac_query_representatives.faa`): QC-passing, triad-complete phaC, one representative per 70%-identity cluster.
- **Search:** whole proteome of each target genome, not just neighborhoods of known PHA genes (`cluster/run_phac_recovery_download_proteomes.sbatch`, then `cluster/run_novel_phac_mmseqs_search.sbatch`, which prints the candidate count).
- **Download fix:** OMDB's static per-genome files at `sunagawalab.ethz.ch` now return 404; `write_genome_download_manifest` builds `motus-api.microbiomics.io` URLs (`file_type=gene_faa`) instead.

### 13.1 Candidates and triad screen

The search returned **13,497 candidate genes in 3,857 of the 4,170 target genomes**. Each gene was tiered by its best hit to a validated phaC (`extract_novel_phac_candidates.py`) and scored for the catalytic triad with the same HMM-column definition used for `phac_catalytic_triad.tsv` (`check_novel_phac_candidate_triads.py`; re-scoring 3,000 already-scored atlas proteins with this script reproduced their calls exactly).

| Tier | Best hit to a validated phaC | Genes | Triad complete |
|---|---|---:|---:|
| A | ≥50% identity, ≥80% of both proteins aligned | 696 | 502 (72.1%) |
| B | 30–50% identity, ≥80% of both | 1,787 | 128 (7.2%) |
| C | <30% identity, ≥80% of both | 2,213 | 0 |
| D | ≥80% of the gene aligned, not of the query | 3,406 | 119 (3.5%) |
| E | partial / domain-only | 5,395 | 16 (0.3%) |

The tier gradient is the expected one: complete triads concentrate in the high-identity, full-length tiers and vanish entirely below 30% identity, so the screen is not manufacturing candidates out of alignment noise. A further 724 genes carry Ser or Thr at the nucleophile position with Asp and His intact — generic α/β hydrolases, not synthases, and not pursued.

### 13.2 Most triad-complete hits are bookkeeping, not discovery

Candidate sequences were matched against the phaC target sequences, which are NR100 (amino-acid-exact), so an exact match identifies a candidate as a protein the atlas already holds (`classify_novel_phac_candidates.py`). Of the 765 triad-complete genes:

| | Genes | Genomes | What it is |
|---|---:|---:|---|
| Already a QC-passing phaC target | 258 | 206 | The genome is phaC-positive and was mis-recorded by the 5-genome metadata cap (§2) |
| A phaC target QC removed | 181 | 179 | QC dropped it because the one reference it best matched is on the bad-reference list |
| Not in the phaC target set at all | 326 | 320 | Genuine finds |

The middle row is the one worth acting on methodologically: **127 of the 128 triad-complete tier-B genes are proteins QC removed**, full-length and triad-complete at 30–50% identity to validated synthases. Excluding a hit on the identity of its single best-matching reference therefore has real false negatives on divergent proteins, which match a bad reference best only because no good reference is close. The rule has not been changed, and the published counts do not include these 181; they are a known, bounded under-count.

### 13.3 The genuine finds: 255 new phaC genes in 249 genomes

Restricting to proteins absent from the phaC target set **and** in genomes with no QC-passing phaC gives **255 genes in 249 genomes** (71 further new proteins are additional paralogs inside genomes that are already phaC-positive). These are not re-calls of the QC-removed hits: in the 213 of the 249 genomes that did have a phaC-family hit before QC, the new gene is a different locus, with no sequence or gene-id correspondence to the removed protein. They were missed because OMDB's family assignment is annotation-based, so a synthase whose best annotation hit was something else never entered the phaC family and no reference-based pass over that family could have recovered it.

| Tier | Genes | Identity to nearest validated phaC | Length |
|---|---:|---|---|
| A | 167 | median 67% (min 53%) | median 415 aa |
| D | 74 | median 75% (min 61%) | median 420 aa |
| E | 13 | median 63% | median 503 aa |
| B | 1 | 41% | 557 aa |

They are a coherent set rather than a grab-bag: 60 distinct validated queries recruited them, the most prolific accounting for 46. Against the three NCBIFam class models, 222 of 255 best-match class III (TIGR01836) — but **none reaches that model's trusted cutoff**, where 45% of the validated set does, and only 4 of the 249 genomes carry phaE and none carries phaR_synthase, against 25% phaE among atlas genomes whose only synthase is class-III-like. So they are short (~415 aa), class-III-like in model preference, and divergent from all three characterised classes without the partner-subunit context of a real class III system. Their composition is narrow: **247 of 255 are Pseudomonadota** (188 Alphaproteobacteria, 59 Gammaproteobacteria), 222 marine, spread over 82 studies.

What this does and does not establish: at 53–99% identity over ≥80% of both proteins to a triad-complete validated synthase, the tier-A and tier-D genes are confidently phaC-family proteins with an intact active site, and the headline claim the search was built to test — that a rich PHA pathway with no phaC means a synthase beyond sequence detection — is **not** supported, since nothing triad-complete survives below 30% identity. The remaining question — whether the short length is a real architecture or truncated gene calls — is settled by structure in §13.4.

### 13.4 Structure: the short architecture is real

All 255 were folded with ESMFold and compared to the folded audited reference set with Foldseek (`cluster/run_novel_phac_structure_prediction.sbatch`, then `cluster/run_foldseek.sbatch`; read out by `structure_prediction/analyze_novel_phac_structures.py` → `novel_phac_structural_verdicts.tsv`).

**Every one of the 255 returned a structural hit, and every one matches a synthase fold.** TM-score over the alignment is median 0.909 with a 10th percentile of 0.901 — the whole set clears the 0.5 same-fold convention and 100% clears 0.7. Scored against query length instead, 254 of 255 clear 0.5 and 221 clear 0.7; the lower figure is the expected consequence of these proteins being *longer* than the short references they match, which caps a query-normalised score.

**They are not truncated gene calls.** That was the open question from §13.3, and the coverage answers it directly: the structural alignment covers a median **91.4% of the reference** and **89.9% of the query**, and 237 of 255 clear 75% reference coverage. A truncated call would align well over a fraction of its reference; these align across essentially all of it. The ~415 aa median length is a real, compact architecture. Splitting by length makes the same point — genes under 420 aa cover 77.0% of their reference against 91.4% for the longer ones, both far above what truncation would give.

| Tier | n | TM (alignment) | TM (query) | Reference coverage | Length | Sequence identity |
|---|---:|---:|---:|---:|---:|---:|
| A | 167 | 0.910 | 0.756 | 0.914 | 415 aa | 67.4% |
| D | 74 | 0.906 | 0.743 | 0.909 | 420 aa | 75.0% |
| E | 13 | 0.907 | 0.611 | 0.914 | 503 aa | 62.6% |
| B | 1 | 0.977 | 0.954 | 0.498 | 557 aa | 40.8% |

**Headline: 237 genes in 232 genomes are complete synthase folds** (TM ≥ 0.7 over the alignment and ≥75% reference coverage) — 229 Pseudomonadota (174 Alphaproteobacteria, 55 Gammaproteobacteria), 205 marine, across 80 studies. The remaining 18 are the same fold at partial reference coverage, not failures.

Their structural best hits concentrate on the same short references the sequence search did: A0ABU2DYI9 (*Burkholderia* PhaC, 373 aa) for 152, A0A1Y2MK30 (*Pseudonocardia*, 452 aa) for 66, A0A0K8MDT7 (*Caedimonas*, 380 aa) for 14. Combined with §9.8's finding that ~1,030 proteins already in the atlas sit in the same corner of sequence space, this is one widespread, genuinely compact phaC group that the reference set represents with two or three distant proteins.

**They have no class III/IV partner subunit, so the class III model preference is misleading.** With the uncapped phaE and phaR_synthase membership lists (§5.x), only **4 of the 249 candidate genomes (1.6%) carry phaE and none carries phaR_synthase**. The comparison that matters is against atlas genomes grouped by their own synthase class, measured identically:

| Genome group | n | phaE | phaR_synthase |
|---|---:|---:|---:|
| Atlas, class III-model phaC only | 8,756 | 30.1% | 4.5% |
| Atlas, class I-model phaC only | 15,808 | 0.4% | 0.0% |
| **The 255 candidates** | **249** | **1.6%** | **0.0%** |

They pattern with class I, not class III, despite 222 of 255 best-matching the class III HMM — and class I is the single-subunit class. So these are **compact single-subunit synthases**: ~415 aa, the length of a class III PhaC, with the partner-free genomic context of a class I. That is not a combination the canonical four-class scheme accommodates, and it is the most interesting thing about this set. The caveat is the same one §5.x raises — phaE detection is weak atlas-wide because 94.7% of its reference baits are wrong-gene — but the class III comparison group is measured the same way and still reaches 30.1%, so the depletion is relative to an equally-handicapped baseline rather than an absolute claim.

**Figure:** `figures/novel_phac_length_vs_coverage.png` (`figures/scripts/plot_novel_phac_length_vs_coverage.py`) plots length against reference coverage, coloured by TM-score. Reference coverage rather than query coverage is the y axis on purpose: a fragment aligns over most of *itself* by construction, so query coverage cannot tell a truncation from a compact protein, while the reference side shows directly whether half the fold is missing. The main mass sits at ~419 aa and 91.4% coverage. The 18 below the 75% line are mostly the shortest candidates (under 350 aa), which are the ones that may genuinely be partial calls.

One limit, stated because the script reports it: the catalytic triad here is the alignment-column call from §13.1, not the geometric one. The PDB files stayed on the cluster, so `find_structural_triad.py` was not run on these; the verdicts read "active site not measured" rather than asserting a closed triad. Copying the structures back would close that.

**Files:** `phac_recovery/build_novel_phac_query_set.py`, `novel_phac_query_representatives.faa`, `qualifying_genomes.txt`, `genome_download_manifest.tsv`, `extract_novel_phac_candidates.py`, `novel_phac_candidates.tsv`, `check_novel_phac_candidate_triads.py`, `novel_phac_candidate_triads.tsv`, `classify_novel_phac_candidates.py`, `novel_phac_candidate_verdicts.tsv`, `novel_phac_new_candidates.tsv`, `novel_phac_new_candidates.faa`; `cluster/run_phac_recovery_download_proteomes.sbatch`, `cluster/run_novel_phac_mmseqs_search.sbatch`; `phaatlas/pipeline/phac_recovery.py`. Structure step, ready to run: `structure_prediction/build_novel_phac_fold_input.py` → `novel_phac_candidates.faa` (registered in `fold_manifest.tsv` as its own query set), folded by `cluster/run_novel_phac_structure_prediction.sbatch`, compared by `cluster/run_foldseek.sbatch` with `QUERY_SETS=novel_phac_candidates`, read out by `structure_prediction/analyze_novel_phac_structures.py`.

---

## 14. Verification of manuscript sentences (2026-11-23)

Each claim below was checked directly against the tables rather than against
earlier prose in this document. Two were wrong and are corrected here.

### 14.1 "the 4,170 genomes that lacked a detectable phaC but carried more than five other pha genes" — correct

`phac_recovery/qualifying_genomes.txt` holds exactly **4,170 lines, all
unique**. Consistent with §12/§13's target set. The 7,826 in
`phac_recovery/README.md` remains stale (pre-dates the 2026-09-22 QC rebuild).
Note for drafting: 4,170 is the set *searched*; hits came back in 3,857 of them.

### 14.2 "[N] of 255 have a tight Cys-Asp-His triad" — this number does not exist

The geometric triad check was **never run on the 255 novel candidates**. In
`structure_prediction/novel_phac_structural_verdicts.tsv` the columns
`triad_tight`, `nucleophile`, `nuc_his_dist_A`, `his_asp_dist_A` and
`mean_plddt` are empty for all 255 rows, and every verdict reads "complete
synthase fold (active site not measured)" (237) or "synthase fold, partial
coverage of reference" (18). Cause: `structure_prediction/esmfold_out/novel_phac_candidates/`
is empty — only the Foldseek summary came back from the cluster, not the
per-candidate PDBs. To obtain the number, retrieve those PDBs and run
`catalytic_domain/find_structural_triad.py` over them.

Two further errors in that draft sentence:

- **All 255 have Cys at the nucleophile column; none are Ser or Thr.** The
  alternative-nucleophile result (11 Ser + 1 Thr of 59) is from the divergent35
  population, §9.12 — a different set. "Cys/Ser-Asp-His" is wrong here.
- The sequence-level answer is **255/255 `triad_complete=True`**, which is
  circular: triad completeness was the filter used to build the set.

### 14.3 The usable replacement: the lipase box

Of the 255 candidates, only **3 carry the canonical G-x-C-x-G lipase box**
(G at HMM column 305, Cys at 307, G at 309); **252 fall outside it**. This
generalises the single Haliangium observation to the whole set and needs no
structures. Also note `fully_covered=True` for all 255.

Wording flag: "only the geometry identified it" overstates the case. The triad
in all 255, Haliangium included, was identified by HMM alignment columns. The
structure's contribution was showing the two triads superpose (Cα 0.49 / 1.67 /
1.23 Å, catalytic Cys Sγ–Sγ 0.52 Å).

### 14.4 Are singleton clusters technical artifacts? No — on coverage

"Singleton" has two meanings in this project and they differ by a factor of
three. Both computed; `best_tcov` (coverage of the best reference) is the
fragment test, since query coverage cannot distinguish a fragment from a
compact protein (§13.4).

**Cluster level** — one of the 4,345 70%-identity clusters carried by exactly
one genome, scored on cluster representatives:

| | Singleton | Non-singleton |
|---|---:|---:|
| n | 1,752 (40.3%) | 2,593 |
| covers ≥75% of reference | **89.0%** | 91.7% |
| median reference coverage | 0.954 | 0.955 |
| complete triad (alignment) | 67.2% | 85.5% |
| both criteria | **63.2%** | 80.2% |
| median identity to reference | 54.0% | 57.9% |
| qTM ≥0.5 | 91.0% (n=1,601) | 95.3% (n=1,987) |

Failure modes for the 1,752 singleton representatives: both pass 1,107 (63.2%),
triad only fails 453 (25.9%), both fail 122 (7.0%), coverage only fails 70 (4.0%).

**Fig. 4B representative level** — a representative whose cluster is carried by
one genome:

| | Singleton | Non-singleton |
|---|---:|---:|
| n | 1,841 (11.6% of panel) | 14,026 |
| covers ≥75% of reference | **89.4%** | 93.9% |
| median reference coverage | 0.955 | 0.980 |
| qTM ≥0.5 | 91.7% | 95.1% |
| complete triad (alignment) | 73.8% | 77.5% |
| both criteria | 69.1% | 73.8% |
| median identity to reference | 53.6% | 64.6% |

**Conclusion.** Quote the coverage number (89.0% cluster level / 89.4%
representative level), not the combined one. The combined figure is dragged
down almost entirely by the triad call, and §9.11 already established that the
alignment-column method produces false negatives on divergent sequences — the
CARD22-1 copy `...184878` is the worked example (`triad_complete=False` by
alignment, tight Cys175/Asp335/His374 at 3.19 Å / 2.73 Å geometrically).
Singletons are the more divergent population, so they absorb more of that
error; quoting 63% invites a reviewer to read a method artifact as evidence for
the artifact hypothesis being dismissed. Median reference coverage is
*identical* between singletons and non-singletons (0.954 vs 0.955), which is
the strongest single statement available.

Caveat to carry: coverage and triad completeness test truncation, not
chimerism. qTM ≥0.5 is the closest available chimera test, since a fused
chimera should fold poorly as one domain.

### 14.5 Endemism, decoupled from rarity

43.4% of clusters (1,882 of 4,340 in `figures/phac_cluster_landscape.tsv`) sit
at a single location, and 1,488 of the 1,752 singletons are single-location —
but for a singleton that is true by construction, since a cluster in one genome
can only be at one place. The non-circular numbers:

| Cluster occupancy | Clusters | Single-location | % |
|---|---:|---:|---:|
| ≥2 genomes | 2,358 | 394 | **16.7%** |
| ≥5 genomes | 1,098 | 44 | 4.0% |

Also worth stating in the manuscript: explanations "undersampling" and
"technical artifact" are **not independent**. Chao2 is computed from the
singleton count (Q1 = 1,752, exactly the singleton total; §7), so artifactual
singletons would inflate Chao2 directly. The artifact check is a precondition
for the undersampling argument, not a parallel alternative.

### 14.6 Desulfoluna recurrence and copy accounting

Verified correct for the Fig. 9A sentence: **11 genomes**, **3 studies**
(CARD22-1 ×5, PELI21-1 ×4, RSGB23-1 ×2), **2 habitats** (Coral tissue ×5,
Marine sediment ×4; the two RefSeq isolates carry `ecosystem_type=NA`),
**9 shared paralog clusters**, and the cultured isolates are *D. butyratoxydans*
(`RSGB23-1_GCF-900699765-V1`) and *D. spongiiphila* (`RSGB23-1_GCF-902498735-V1`).
All 9 clusters are carried by more than one genome; **6 of the 9 cross study
boundaries**, and `paralog 187468` spans all three studies and 8 of 11 genomes.

**Corrected: four confident copies, not five.** The genome has 7 QC-passing
copies. `...187467` (541 aa) fails the triad check by **both** methods —
alignment columns say incomplete, and geometrically the triad is open
(C183/D188/H184) with zero pocket volume — and `figures/scripts/_deep_dive_copies.py`
excludes it as "not a functional synthase". That leaves **6 triad-complete
copies**, matching Fig. S3 / §9.13's six. Two of those six are the
phaC/phaZ-ambiguous long copies (708 aa `...184878`, 39.0 vs 44.8 phaZ;
736 aa `...189118`, 41.0 vs 43.6 phaZ). So: **4 confident + 2 uncertain = 6**,
with a seventh excluded. Writing "five confident and two uncertain" silently
readmits `...187467` and contradicts the supplemental figure.

Keep straight: `...184878` is `triad_complete=False` by alignment but has a
**closed** triad structurally, so it is uncertain for the phaZ reason, not the
triad reason.

**Stale number in this document:** §9.10 still says the CARD22-1 circos has "46
confirmed copies, 99 chords". The current `figures/card22_desulfoluna_circos_nodes.tsv`
has **38 copies** across 11 genomes and 9 clusters, after the 2026-09-25 triad
filter. The 9 clusters figure is unchanged.

### 14.7 Genes vs genomes: 38,744 is a genome count

A draft sentence read "identify 38,744 phaC genes in 31,464 genomes". Both
numbers are genome counts — one correct, one superseded. What each quantity is:

| Count | Quantity |
|---:|---|
| 61,998 | QC-passing protein–genome pairs (gene occurrences) |
| 38,744 | phaC-positive genomes, uncapped — the figure to quote |
| 33,770 | distinct NR100 protein sequences |
| 15,867 | representatives after 95% dereplication (Fig. 4B) |
| 4,345 | clusters at 70% identity |
| 31,464 | capped genome count, superseded (§2) |

Recommended phrasing: "identify phaC in 38,744 genomes, comprising 33,770
distinct protein sequences." Avoid "genes": the catalogue is non-redundant at
100% identity, so two identical copies in one genome collapse to one pair and
61,998 is a lower bound. Do not confuse it with §7's 61,219 genome–cluster
pairs, a different quantity.

---

## 15. Public data explorer and Zenodo deposit (2026-11-23)

### 15.1 The site (`docs/`, commit 5849d3b)

A static exploratory browser, deliberately **not** a reproduction of the
paper's figures: it exists so a reader can ask their own question. Three views
over three granularities, with faceted filters, a Robinson occurrence map and
CSV export of any selection.

Generated payload (`site_build/build_site_data.py`):

| File | Rows | Size |
|---|---:|---:|
| `genomes.csv` | 241,864 | 13.88 MB |
| `genome_names.csv` | 241,864 | 8.46 MB |
| `proteins.csv` | 33,770 | 1.96 MB |
| `occurrences.csv` | 58,951 | 1.50 MB |
| `clusters.csv` | 4,345 | 0.12 MB |
| `lookups.json` | — | 0.17 MB |
| `land.json` | 128 rings, 5,129 points | 0.07 MB |

About 26 MB raw, roughly 5–6 MB transferred since GitHub Pages gzips text in
flight. No server, no WASM, no tile service: repeated strings are integer codes
resolved through `lookups.json`, filtering is a linear scan over typed arrays,
and the coastline is parsed out of `figures/assets/naturalearth/ne_110m_land.shp`
directly by `site_build/build_land_outline.py` (pyshp is not installed).

Coverage figures the site exposes: 226,865 of 241,864 genomes carry
coordinates; 36,981 of the 38,744 phaC-positive genomes have a metadata row and
can be mapped, leaving **1,763 with none**; 58,951 of 61,998 protein–genome
pairs are mappable, so **3,047 occurrences cannot be plotted**. qTM exists for
15,867 of 33,770 proteins. Triad complete for 27,575 of 33,770 (81.7%);
691 proteins predicted stable at ≥60 °C.

**The cap correction is applied in the generator, not inherited.** phaC
presence comes from the uncapped membership list (38,744 genomes); the other 15
families come from `genome_family_matrix.tsv` and are therefore lower bounds,
which `meta.json` and the site's About panel state explicitly.

Verification before commit: the browser loader parses every file with counts
matching `meta.json` and no out-of-range row in the occurrence grouping; the
JavaScript Robinson projection agrees with `figures/scripts/_simple_world_map.py`
to six decimals on seven test points, including 39.02 °E / 22.18 °N →
0.565381, 0.371926; and the generated data reproduces the Desulfoluna
deep-dive genome (7 phaC copies, 5 triad-complete by alignment, Desulfobacterota
/ *Desulfoluna* / Coral tissue at 22.18 °N 39.02 °E), 1,752 singleton clusters,
1,882 single-location clusters, and a largest cluster of 1,201 genomes.

Worked query, as an illustration of what the site is for: class I + triad
complete + predicted stable ≥65 °C + qTM ≥0.85 returns **15 proteins** — a
question currently unanswerable without writing Python against nine tables.

**Not yet done:** GitHub Pages must be switched on manually (Settings → Pages →
Deploy from branch → `main` / `/docs`). Until then the files are in the repo
but unpublished.

### 15.2 The deposit (`zenodo/`)

`zenodo/build_deposit.py` stages **39 files, 293 MB** with
`MANIFEST.tsv` carrying byte size, data-row count and SHA-256 per file. The
payload is gitignored (`zenodo/*/`) and rebuildable; only README, manifest and
script are committed. Contents by group: gene annotations 104 MB (13 families
plus the family matrix and all-genome taxonomy), structure 129 MB (Foldseek
hits, verdicts, pocket geometry, and 2,108 ESMFold models as a 123 MB tarball),
thermostability 35 MB, clustering 14 MB, environment 5.7 MB, figure source
tables 2.9 MB, catalytic site 2.5 MB, novel candidates 0.55 MB.

Gzip ratios are high because these are repetitive TSVs — the 87 MB phaC
metadata table compresses to 6.99 MB, 12:1.

The README's Caveats section records, in order: the 5-genome cap and that all
non-phaC family counts are lower bounds; that the WOA23 joins used the capped
31,443-genome subset; that triad completeness is a floor; that structures and
thermostability are predictions; that qTM covers representatives only; and that
PhaC and PhaZ share a fold so an intact triad does not establish synthase
function. Citation is a placeholder pending publication.

### 14.8 Habitat metadata coverage of the phaC-positive genomes

Denominator is the uncapped 38,744, and the source is
`omdb_all_genomes_with_locations.tsv`, which has a row for all 274,282 OMDB
genomes.

| | Genomes | % of 38,744 |
|---|---:|---:|
| Habitat label present | **35,303** | **91.1%** |
| No habitat label | 3,441 | 8.9% |

`ecosystem_compartment`, `ecosystem_name`, `ecosystem_type` and `sample_source`
have **identical** coverage — they travel as a block, so there is no partial
tier to recover. The 8.9% gap is not scattered missingness: **3,391 of the
3,441 carry `DEPRECATED` in the environment field** and the other 50 are blank,
and **none of the 3,441 has coordinates**. It is one block of samples OMDB has
withdrawn, which is a cleaner thing to state than a bare percentage.

| Habitat | Genomes | % of 38,744 |
|---|---:|---:|
| Seawater | 25,937 | 66.9% |
| Marine Porifera tissue | 2,676 | 6.9% |
| Marine sediment | 1,873 | 4.8% |
| Marine biofilm | 1,049 | 2.7% |
| Brackish sea water | 712 | 1.8% |
| Marine Hydrozoa tissue | 443 | 1.1% |
| Marine algae thallus | 257 | 0.7% |
| Coral tissue | 238 | 0.6% |
| Animal bone biofilm | 238 | 0.6% |
| Sea ice | 215 | 0.6% |
| Estuarine sediment | 199 | 0.5% |

**Source matters here**, and §15.1's original build used the weaker one:

| Source | Covers | With habitat | With coordinates |
|---|---:|---:|---:|
| `genome_family_matrix.tsv` | 36,981 (95.4%) | 33,863 (87.4%) | — |
| `omdb_all_genomes_with_locations.tsv` | **38,744 (100%)** | **35,303 (91.1%)** | 34,799 (89.8%) |

The earlier statement that 1,763 phaC-positive genomes "have no metadata row"
is true only of the matrix. All 1,763 have a locations row; 1,475 have a
habitat and 1,474 have coordinates. Quote **35,303 / 91.1%** for habitat.

---

## 16. Explorer rebuilt on the full-coverage metadata sources (2026-11-24)

Supersedes the coverage figures in §15.1. Three source changes, one of which
fixed a silent bug.

**Taxonomy and provenance** now come from `omdb_all_genome_taxonomy.tsv` and
`omdb_all_genomes_with_locations.tsv` (274,282 genomes each) rather than
`genome_family_matrix.tsv` (241,864). Family counts and the architecture label
still come from the matrix, which is their only source.

**Depth was broken and is now real.** `genome_family_matrix.tsv` carries
`depth_m` and `depth_zone` columns that are **empty in all 241,864 rows**, so
the site's depth filter had no data behind it from launch until this rebuild.
Depth now comes from `phaC_unique_targets_with_metadata_depth.tsv`, and because
depth is a property of the *sample* rather than the genome, a genome without a
depth of its own inherits the depth of another genome from the same sample.
That lookup is what §5 of this document predicted would raise phaC depth
coverage to 14,155, and it lands exactly there.

**The 1,763 matrix-less phaC carriers are now in the atlas**, flagged `prof=0`
because their counts for families other than phaC were never measured.

| | Before (§15.1) | After |
|---|---:|---:|
| Genomes in the site | 241,864 | **243,627** |
| With coordinates | 226,865 (93.8%) | **228,339 (93.7%)** |
| With a habitat | not recorded | **230,566 (94.6%)** |
| With a depth | **0** | **106,113** |
| Mappable occurrences | 58,951 | **61,998** |
| Unplaceable occurrences | 3,047 | **0** |

Of the 38,744 phaC-positive genomes: 35,303 have a habitat (91.1%), 34,799
coordinates (89.8%), 14,155 depth (36.5% — 34,222 of the atlas total from the
genome's own record and 71,891 inherited from its sample).

Payload grew from 26.0 MB to 27.2 MB raw (`genomes.csv` 13.88 → 14.86 MB), still
roughly 5–6 MB transferred after Pages' gzip.

**Checks moved into the repo.** `site_build/check_site.mjs` runs the real
`docs/*.js` in a Node vm against the generated files and covers data-versus-
manifest agreement, index integrity (the reverse occurrence index is verified
an exact inverse over all 61,998 edges), the project facts in §14.6, page
wiring, the Robinson projection against `figures/scripts/_simple_world_map.py`,
and map interaction driven by synthetic pointer events. Run it after every
rebuild: `node site_build/check_site.mjs`.

---

## 17. Figure 6 row labels (`figures/phac_cluster_biogeography.png`, 2026-12-11)

Panel B's rows were labelled with a bold black **Cluster** over a grey line
carrying the genus and genome count. "Cluster" is true of all ten rows and so
distinguishes none of them, while the part a reader compares across rows sat
in the weaker style. The emphasis is now inverted:

```
[marker]  Sulfitobacter · 397 genomes      <- genus bold italic, count regular, dark
          cluster 45457530                 <- grey
```

The cluster id moves into the grey line as the row's name. It is needed: the
three cosmopolitan rows are all *Sulfitobacter*, so genus alone does not
identify them, and the id is what cross-references the supplementary tables and
the explorer site. Ids shown are the catalogue suffix with leading zeros
stripped, matching the explorer's protein and cluster ids.

Rows, in figure order, for the legend text:

| Group | Genus | Genomes | Cluster |
|---|---|---:|---|
| Cosmopolitan | *Sulfitobacter* | 455 | 18755333 |
| Cosmopolitan | *Sulfitobacter* | 397 | 45457530 |
| Cosmopolitan | *Sulfitobacter* | 241 | 126950826 |
| Single-locality | *Robiginitomaculum_A* | 17 | 226102035 |
| Single-locality | *Ferroglobus* | 13 | 128699032 |
| Single-locality | *Qipengyuania_C* | 9 | 113256229 |
| Single-locality | *Janibacter* | 9 | 236050034 |
| Deepest-reaching | *Nitrosopelagicus* | 380 | 22439766 |
| Deepest-reaching | *Nitrosopumilus* | 713 | 117564048 |
| Deepest-reaching | *Phenylobacterium* | 38 | 90434779 |

Two notes for anyone regenerating it. The genus is set with mathtext
`\mathbfit`, because `\mathit` renders at regular weight and left the genome
count looking like the headline; the script probes for that command and falls
back to `\it` on an older matplotlib. GTDB suffixes such as `Qipengyuania_C`
contain an underscore, which mathtext would read as a subscript, so it is
escaped. The row labels sit outside the axes with clipping off, so the script
now measures them against the first gridline and prints the margin — currently
2.27 in wide with 0.11 in to spare — rather than letting an over-long label run
silently under the plot.

**This figure needs `.venv/bin/python`, not the miniforge interpreter**: it
draws the coastline through `_simple_world_map.py`, which needs pyshp, and only
the repo venv has it (pyshp 3.1.6, with matplotlib 3.10.9 and Arial available).

---

## 18. Were the Desulfoluna phaC copies acquired horizontally? (2026-12-11)

`catalytic_domain/assess_desulfoluna_phac_hgt.py` →
`desulfoluna_phac_hgt.tsv`, `desulfoluna_phac_copies.faa`

No BLAST binary, no NCBI access and no nucleotide sequence for this genome
exist locally, so the test used is the part that can be done rigorously with
what the project holds: the all-vs-all MMseqs2 search of every atlas phaC
against every other (`catalytic_domain/selfsearch/hits.tsv`, 133 hits across
the seven copies) joined to GTDB taxonomy. The question per copy is the
standard one — **is the nearest relative in the same phylum as the host?**

### The answer is the same for all seven copies: no transfer signal

| Copy | aa | Class | Closest *Desulfobacterota* | Closest other phylum | Gap |
|---|---:|---|---|---|---:|
| 41184878 | 708 | I | **99.2%** *Desulfoluna* | 43.0% Myxococcota | 56.2 |
| 41185226 | 578 | I | **97.7%** *Desulfoluna* | 50.8% Pseudomonadota (*Sedimenticola*) | 46.9 |
| 41185910 | 577 | III | **99.6%** *Desulfoluna* | 42.9% Pseudomonadota (*Neptunomonas*) | 56.7 |
| 41187467 | 541 | I | **88.4%** *Desulfoluna* | 50.6% Pseudomonadota (*Nisaea*) | 37.8 |
| 41187468 | 380 | III | **98.6%** *Desulfoluna* | none in its hits | — |
| 41187880 | 372 | III | **99.4%** *Desulfoluna* | none in its hits | — |
| 41189118 | 736 | I | **97.0%** *Desulfoluna* | 50.0% SAR324 | 47.0 |

Every copy's nearest relatives are other *Desulfoluna* genomes at 88.4–99.6%
identity, and the closest relative outside Desulfobacterota is **37.8 to 56.7
percentage points further away**. All seven 70%-identity clusters are
Desulfobacterota-only (`cluster_phyla` in the TSV). Two copies (41187468,
41187880) have no outside-phylum hit at all.

A recently transferred gene looks like the opposite of this: closest relatives
in a distant lineage, at an identity far above what the phylum-level distance
would predict. Nothing here does.

### What the pattern does say

The top hits are in *other* Desulfoluna genomes rather than in this one, at
97–99.6%. Read with §14.6 — the same paralog clusters recur across 11
*Desulfoluna* genomes from three studies — this places the **expansion before
the divergence of these Desulfoluna lineages**: an old, lineage-resident
paralog family, not a recent acquisition. The copies' mutual divergence (as low
as 28% identity between some pairs, §9.4) says the duplications themselves are
old.

### Limits, which matter more than the result

1. **The search pool is ocean-metagenome phaC only.** A donor outside the OMDB
   catalogue is invisible, so "no close outside-phylum relative" is weak
   evidence. This is the main reason to run NCBI nr.
2. **No nucleotide sequence**, so the direct compositional tests — GC content
   and codon usage of each copy against the genome average — could not be run.
   That is where evidence of *recent* acquisition would show most clearly.
3. **No genome annotation locally**, so mobile-element context (transposases,
   integrases, integrons flanking a copy) was not checked. §9.4 established the
   scaffold positions and the phaE–phaC–phaJ operon on scaffold_12, which is
   the opposite signal: an intact, co-located functional module.
4. **Ancient transfer is undetectable this way.** The test can only rule out
   recent transfer from a sampled donor.

### To take it further

`catalytic_domain/desulfoluna_phac_copies.faa` holds all seven sequences with
headers carrying length, class relative, triad status and scaffold position, so
a hit table reads without coming back to this document. Searching it against
NCBI nr addresses limit 1 directly. Limits 2 and 3 need the genome's nucleotide
sequence and gene calls pulled from OMDB, after which GC/codon-usage deviation
and a flanking-gene scan are both straightforward.
