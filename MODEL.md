# ASFate model and annotation protocol

## Frozen predictor

The tool package version and the model version are independent. ASFate 0.1.0 uses predictor release 2026.12.05.1, the 154-WWTP portable checkpoint used for the culturable-genome screen. The 134-plant development model used with 20 study-held-out plants is a separate fit. Its validation statistics do not describe this checkpoint.

The prediction engine, binary model, KO order and original internal-validation replay files were copied without retraining. Asset hashes are checked at load time. The balanced RBF SVM has 1,236 support vectors and a sigmoid calibration trained by cross-validation. Inputs are 10,117 binary KOs. Neither taxonomy nor ARG, MGE or pollutant database features enter prediction.

## Class assignment

Let p denote the calibrated score for Enriched. The provisional class is Enriched for p ≥ 0.5 and Loss otherwise. A call requires both a provisional class probability of at least 0.80 and a nearest same-class reference Jaccard distance at or below that class's cutoff. Reference distances use binary KO vectors from the 3,069 training genomes.

| Screened result | Probability criterion | Maximum distance |
| --- | --- | --- |
| Enriched | p ≥ 0.80 | 0.5835879173334615 |
| Loss | 1 − p ≥ 0.80 | 0.5930966666098134 |
| Uncertain | Any failed screen | — |

The cutoffs are the class-specific 95th percentiles from training out-of-fold nearest-reference distances. The two diagnostic columns Low_probability and Outside_reference_distance specify the reason for Uncertain. Exact matches to training profiles are flagged. They cannot be used as independent performance observations.

## FASTA protocol

1. Use Prodigal in meta mode, or the named fallback. Treat all contigs in one file as belonging to one genome. Keep an unambiguous protein-to-genome mapping.
2. Use the [2025-08-01 KOfam release](https://www.genome.jp/ftp/db/kofam/archives/2025-08-01/) for 10,115 KO families. Search proteins with PyHMMER, fixed Z = 26,988,072 and E = 0.1, using included hits only. Directly call the [PyKofamSearch](https://github.com/jolespin/pykofamsearch) 2026.7.21 library function `filter_hmmsearch_threshold` with the curated full or domain cutoff, scale 1.0 and no heuristic rescue. Calling the function exposes the fixed search-space parameter and the original HMMER output. Apply the project's additional one-decimal HMMER target score check.
3. Replace K10944 and K28504 using their [2026-10-01 profiles](https://www.genome.jp/ftp/db/kofam/archives/2026-10-01/). These two model inputs use the original separate search (E and domE 1,000,000), followed by their curated full or best-domain target-score cutoffs. Keep both calls if both pass, as in the binary training matrix.
4. A KO is present when at least one protein passes its rule. Confirm full model-feature coverage in every protein block. The output matrix follows KO_order.txt. Report the actual gene caller, versions, database fingerprints and coverage in the run metadata.

Reference checksums bind the release to a reproducible set of downloaded profiles. Checksum agreement does not imply that changing the gene caller or search library preserves every gene call. Use the project versions for strict comparisons. The 767-profile replay checks the released classifier only. The assembly round trip checks the consistency of the two interfaces. Neither check constitutes a new ecological validation.
