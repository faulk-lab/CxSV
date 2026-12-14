| quantity | v1.3 (1,619; manuscript 0.5) | v1.3 restricted to the 1,560 members | v1.4 (1,560) | source |
|---|---|---|---|---|
| genomes scored | 1,619 | 1,560 | 1,560 | lofo_collect_v14.py over scores_LOFO.tsv |
| healthy-genome loci | 1,733,865 | 1,661,569 | 1,661,447 | lofo_collect_v14.py over scores_LOFO.tsv |
| Benign_likely / Tier 3 / Tier 2 / Tier 1 loci | 1,705,015 / 22,817 / 5,697 / 336 | 1,636,657 / 20,123 / 4,526 / 263 | 1,636,419 / 20,226 / 4,536 / 266 | lofo_collect_v14.py over scores_LOFO.tsv |
| Tier 1 loci per genome | 0.2075 | 0.1686 | 0.1705 | lofo_collect_v14.py over scores_LOFO.tsv |
| genomes with no Tier 1 | 1,376 (85.0%) | 1,332 (85.4%) | 1,331 (85.3%) | lofo_collect_v14.py over scores_LOFO.tsv |
| Tier 1 private / shared_junctions / public | 157 / 179 / 0 | 126 / 137 / 0 | 126 / 140 / 0 | lofo_collect_v14.py over scores_LOFO.tsv |
| public loci with Tier 1 points capped at Tier 2 | 1 | 1 | 1 | lofo_collect_v14.py over scores_LOFO.tsv |
| gene_dosage mean points per Tier 1 locus (non-zero) | +0.57 (294/336) | +0.57 (230/263) | +0.58 (233/266) | lofo_collect_v14.py over scores_LOFO.tsv gene_dosage_points |
| Tier 1 per genome, ONT 1kGP | 0.2124 (n=1,017) | 0.1631 (n=987) | 0.1641 (n=987) | lofo_collect_v14.py over scores_LOFO.tsv |
| Tier 1 per genome, LRSC R10 | 0.2551 (n=247) | 0.2096 (n=229) | 0.2140 (n=229) | lofo_collect_v14.py over scores_LOFO.tsv |
| Tier 1 per genome, LRSC R9 | 0.1682 (n=220) | 0.1659 (n=211) | 0.1659 (n=211) | lofo_collect_v14.py over scores_LOFO.tsv |
| Tier 1 per genome, PacBio HiFi | 0.1481 (n=135) | 0.1429 (n=133) | 0.1504 (n=133) | lofo_collect_v14.py over scores_LOFO.tsv |
| platform range | 0.148-0.255 | 0.143-0.210 | 0.150-0.214 | lofo_collect_v14.py over scores_LOFO.tsv |
| Tier 1 per genome, sex call male | 0.2327 (n=795) | 0.1789 (n=766) | 0.1828 (n=766) | lofo_collect_v14.py over scores_LOFO.tsv (sex call: v1.3 / v1.4 cn stats) |
| Tier 1 per genome, sex call female | 0.1811 (n=806) | 0.1559 (n=776) | 0.1559 (n=776) | lofo_collect_v14.py over scores_LOFO.tsv (sex call: v1.3 / v1.4 cn stats) |
| Tier 1 per genome, sex call ambiguous | 0.2778 (n=18) | 0.2778 (n=18) | 0.2778 (n=18) | lofo_collect_v14.py over scores_LOFO.tsv (sex call: v1.3 / v1.4 cn stats) |
| Tier 1 per genome, coverage <5x | 0.0435 (n=23) | 0.0476 (n=21) | 0.0476 (n=21) | lofo_collect_v14.py over scores_LOFO.tsv x registry coverage_x |
| Tier 1 per genome, coverage 5-10x | 0.0909 (n=66) | 0.0952 (n=63) | 0.0952 (n=63) | lofo_collect_v14.py over scores_LOFO.tsv x registry coverage_x |
| Tier 1 per genome, coverage 10-20x | 0.1508 (n=610) | 0.1380 (n=594) | 0.1380 (n=594) | lofo_collect_v14.py over scores_LOFO.tsv x registry coverage_x |
| Tier 1 per genome, coverage 20-30x | 0.2877 (n=292) | 0.1951 (n=287) | 0.1986 (n=287) | lofo_collect_v14.py over scores_LOFO.tsv x registry coverage_x |
| Tier 1 per genome, coverage >=30x | 0.2436 (n=628) | 0.1983 (n=595) | 0.2017 (n=595) | lofo_collect_v14.py over scores_LOFO.tsv x registry coverage_x |
| Tier 1 per genome, library-QC PASS genomes | 0.1687 (n=1,595) | 0.1686 (n=1,560) | 0.1705 (n=1,560) | lofo_collect_v14.py over scores_LOFO.tsv |
| Tier 1 per genome, library-QC FLAG genomes | 2.7917 (n=24) | N/A (n=0) | N/A (n=0) | lofo_collect_v14.py over scores_LOFO.tsv |
| conservative mode on flagged genomes: Tier 1 demoted / kept | 112 / 67 | N/A (no flagged members) | N/A (no flagged members; 0 demoted) | lofo_collect_v14.py over scores_LOFO.tsv Library_QC_Gate |
| chrX Tier 1 loci per genome (chrX+chrY) | 0.0185 (0.0185) | 0.0135 (0.0135) | 0.0141 (0.0141) | lofo_collect_v14.py over scores_LOFO.tsv |
| copy-number-track Tier 1 loci (per genome) | 31 (0.0191) | 23 (0.0147) | 23 (0.0147) | lofo_collect_v14.py over scores_LOFO.tsv; CN classes or CN_linked criteria |
|   by class | CN_linked_gain 14, DUP-TRP_INV-DUP 8, CN_linked_loss 5, CN_nested_gain 4 | CN_linked_gain 11, DUP-TRP_INV-DUP 7, CN_linked_loss 3, CN_nested_gain 2 | CN_linked_gain 11, DUP-TRP_INV-DUP 7, CN_linked_loss 3, CN_nested_gain 2 | lofo_collect_v14.py over scores_LOFO.tsv |
| depth-noise gate: libraries flagged (by platform) | 32 (ONT 1kGP 22, PacBio HiFi 10) | 31 (ONT 1kGP 21, PacBio HiFi 10) | 31 (ONT 1kGP 21, PacBio HiFi 10) | v1.3: lofo_v13_per_genome depth_noise_high; v1.4: cn/stats.json sigma > scoring.yaml depth_noise.sigma_max |
| depth-noise gate: healthy loci demoted | 0 | 0 | 0 | lofo_collect_v14.py over scores_LOFO.tsv Depth_Noise_Gate |
| LRSC R10: Tier 2 per genome; genomes with any Tier 1 | 4.5830; 19.0% | 3.7162; 19.2% | 3.7205; 19.2% | lofo_collect_v14.py over scores_LOFO.tsv (test-genome comparator) |
