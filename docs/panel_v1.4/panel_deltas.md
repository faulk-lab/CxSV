| section | quantity | panel-v1.3 | panel-v1.4 | delta | note |
|---|---|---:|---:|---:|---|
| release | release id | cxsv-panel-20261111-aa64baf08272 | cxsv-panel-20261213-aa64baf08272 |  |  |
| release | calling fingerprint | aa64baf08272 | aa64baf08272 |  | identical |
| composition | libraries (all) | 1,619 | 1,560 | -59 |  |
| composition | individuals (all) | 1,582 | 1,560 | -22 |  |
| catalog | per-genome CxSV calls (all) | 1,733,865 | 1,661,579 | -72,286 |  |
| composition | libraries (platform ONT) | 1,484 | 1,427 | -57 |  |
| composition | individuals (platform ONT) | 1,472 | 1,427 | -45 |  |
| catalog | per-genome CxSV calls (platform ONT) | 1,581,341 | 1,511,304 | -70,037 |  |
| composition | libraries (platform PACBIO) | 135 | 133 | -2 |  |
| composition | individuals (platform PACBIO) | 135 | 133 | -2 |  |
| catalog | per-genome CxSV calls (platform PACBIO) | 152,524 | 150,275 | -2,249 |  |
| composition | libraries (cohort 1kGP_LRSC_ONT_CHM13) | 467 | 440 | -27 |  |
| composition | individuals (cohort 1kGP_LRSC_ONT_CHM13) | 467 | 440 | -27 |  |
| catalog | per-genome CxSV calls (cohort 1kGP_LRSC_ONT_CHM13) | 568,340 | 533,695 | -34,645 |  |
| composition | libraries (cohort 1kGP_ONT_1019_CHM13) | 1,017 | 987 | -30 |  |
| composition | individuals (cohort 1kGP_ONT_1019_CHM13) | 1,017 | 987 | -30 |  |
| catalog | per-genome CxSV calls (cohort 1kGP_ONT_1019_CHM13) | 1,013,001 | 977,609 | -35,392 |  |
| composition | libraries (cohort 1kGP_PacBio_CHM13) | 135 | 133 | -2 |  |
| composition | individuals (cohort 1kGP_PacBio_CHM13) | 135 | 133 | -2 |  |
| catalog | per-genome CxSV calls (cohort 1kGP_PacBio_CHM13) | 152,524 | 150,275 | -2,249 |  |
| composition | individuals, superpopulation AFR | 434 | 430 | -4 |  |
| composition | individuals, superpopulation AMR | 245 | 242 | -3 |  |
| composition | individuals, superpopulation EAS | 299 | 294 | -5 |  |
| composition | individuals, superpopulation EUR | 277 | 272 | -5 |  |
| composition | individuals, superpopulation SAS | 314 | 309 | -5 |  |
| composition | individuals, superpopulation unknown | 13 | 13 | +0 |  |
| composition | individuals, sex female | 794 | 782 | -12 |  |
| composition | individuals, sex male | 775 | 765 | -10 |  |
| composition | individuals, sex unknown | 13 | 13 | +0 |  |
| composition | individuals with > 1 library | 35 | 0 | -35 |  |
| catalog | median CxSV calls per genome | 1087.0000 | 1084.0000 | -3.0000 |  |
| junction sites | junction sites | 1,304,862 | 1,108,373 | -196,489 |  |
| junction sites | share of sites seen in one individual | 0.5034 | 0.4339 | -0.0695 |  |
| junction sites | allele number (an, autosomes) | 3,164 | 3,120 | -44 |  |
| junction sites | sites with 1 carrier individuals | 656,926 | 480,952 | -175,974 |  |
| junction sites | sites with 2 carrier individuals | 139,064 | 130,177 | -8,887 |  |
| junction sites | sites with 3-4 carrier individuals | 123,075 | 119,949 | -3,126 |  |
| junction sites | sites with 5-9 carrier individuals | 121,136 | 118,284 | -2,852 |  |
| junction sites | sites with 10-49 carrier individuals | 153,957 | 150,215 | -3,742 |  |
| junction sites | sites with 50-99 carrier individuals | 35,426 | 34,689 | -737 |  |
| junction sites | sites with 100-499 carrier individuals | 51,470 | 50,840 | -630 |  |
| junction sites | sites with >=500 carrier individuals | 23,808 | 23,267 | -541 |  |
| site matching | sites with the same key in both | 964,301 | 964,301 | +0 |  |
| site matching | v1.3 sites without a v1.4 site of the same key | 340,561 |  |  | 170,246 carried only by removed genomes (expected loss); 170,315 with remaining carriers (re-clustered / moved) |
| site matching | v1.4 sites without a v1.3 site of the same key |  | 144,072 |  | new keys from re-clustering |
| site matching | v1.3 sites whose carriers are all non-members | 170,246 |  |  |  |
| site matching | matched sites: v1.4 carriers = v1.3 carriers among members | 904,933 |  |  | of 964,301; fewer 56,195, more 3,173 |
| frequency class | v1.3 common (>=5) -> v1.4 gone | 113,016 |  |  | site-level; key-matched |
| frequency class | v1.3 common (>=5) -> v1.4 rare (2-4) | 2,424 |  |  | site-level; key-matched |
| frequency class | v1.3 common (>=5) -> v1.4 singleton | 1 |  |  | site-level; key-matched |
| frequency class | v1.3 rare (2-4) -> v1.4 common (>=5) | 85 |  |  | site-level; key-matched |
| frequency class | v1.3 rare (2-4) -> v1.4 gone | 34,359 |  |  | site-level; key-matched |
| frequency class | v1.3 rare (2-4) -> v1.4 singleton | 4,604 |  |  | site-level; key-matched |
| frequency class | v1.3 singleton -> v1.4 gone | 193,186 |  |  | site-level; key-matched |
| frequency class | v1.3 singleton -> v1.4 rare (2-4) | 73 |  |  | site-level; key-matched |
| frequency class | v1.3 sites keeping their class | 957,114 |  |  |  |
| allele frequency | matched sites: median AF v1.3 / v1.4 | 0.0006 | 0.0006 | +0.0000 |  |
| allele frequency | matched sites: mean AF shift (v1.4 - v1.3) | 0.0000 | -0.0001 | -0.0001 |  |
| allele frequency | matched sites: |AF shift| > 0.001 |  | 27,455 |  |  |
| allele frequency | matched sites: |AF shift| > 0.01 |  | 379 |  |  |
| allele frequency | matched sites: max |AF shift| |  | 0.2037 |  |  |
| allele frequency | matched sites crossing AF 0.01 (up / down) |  | 52 / 1,426 |  |  |
| allele frequency | matched sites crossing AF 0.05 (up / down) |  | 128 / 254 |  |  |
| panel CxSV loci | panel CxSV loci (merged intervals) | 11,899 | 10,099 | -1,800 |  |
| panel CxSV loci | loci with >= 1 carrier individuals | 11,899 | 10,099 | -1,800 |  |
| panel CxSV loci | loci with >= 2 carrier individuals | 7,072 | 6,508 | -564 |  |
| panel CxSV loci | loci with >= 10 carrier individuals | 3,446 | 3,417 | -29 |  |
| panel CxSV loci | loci with >= 100 carrier individuals | 1,526 | 1,534 | +8 |  |
| panel CxSV loci | median carrier individuals per locus | 2.0000 | 3.0000 | +1.0000 |  |
| panel CxSV loci | loci with identical interval in both | 7,150 | 7,150 | +0 | carrier count changed at 2,107; median change +0 |
| CN PoN | ONT_1kGP_1019: PoN members | 1,013 | 987 | -26 |  |
| CN PoN | ONT_1kGP_1019: male sex reference | 498 | 486 | -12 |  |
| CN PoN | ONT_1kGP_1019: female sex reference | 503 | 489 | -14 |  |
| CN PoN | ONT_1kGP_1019: excluded from chrX/chrY public counting | 2 | 0 | -2 |  |
| CN PoN | ONT_LRSC_R10: PoN members | 235 | 229 | -6 |  |
| CN PoN | ONT_LRSC_R10: male sex reference | 137 | 133 | -4 |  |
| CN PoN | ONT_LRSC_R10: female sex reference | 95 | 93 | -2 |  |
| CN PoN | ONT_LRSC_R10: excluded from chrX/chrY public counting | 1 | 0 | -1 |  |
| CN PoN | ONT_LRSC_R9: PoN members | 212 | 211 | -1 |  |
| CN PoN | ONT_LRSC_R9: male sex reference | 79 | 78 | -1 |  |
| CN PoN | ONT_LRSC_R9: female sex reference | 132 | 132 | +0 |  |
| CN PoN | ONT_LRSC_R9: excluded from chrX/chrY public counting | 1 | 0 | -1 |  |
| CN PoN | PacBio_HiFi: PoN members | 135 | 133 | -2 |  |
| CN PoN | PacBio_HiFi: male sex reference | 70 | 69 | -1 |  |
| CN PoN | PacBio_HiFi: female sex reference | 63 | 62 | -1 |  |
| CN PoN | PacBio_HiFi: excluded from chrX/chrY public counting | 0 | 0 | +0 |  |
| CN PoN | all strata: PoN members | 1,595 | 1,560 | -35 |  |
| CN segments | panel CN segments | 37,562 | 35,385 | -2,177 |  |
| CN segments | CN segments per library (mean) | 23.2007 | 22.6827 | -0.5180 |  |
| CN segments | CN segments of the v1.4 members | 35,299 | 35,385 | +86 | member libraries re-segmented against the v1.4 PoN |
| callability | sites n_sites | 1,304,862 | 1,108,373 | -196,489 |  |
| callability | sites callable_in_all_individuals | 325 | 306 | -19 |  |
| callability | sites callable_in_at_least_half | 830,985 | 645,921 | -185,064 |  |
| callability | sites callable_in_none | 10,921 | 10,368 | -553 |  |
| callability | per-sample callability masks | 1,619 | 1,560 | -59 |  |
| Sniffles2 population | sniffles2_population_sites | 1,019,647 | 998,618 | -21,029 |  |
| Sniffles2 population | clustered_sites | 1,304,862 | 1,108,373 | -196,489 |  |
| Sniffles2 population | sniffles_sites_matched_to_clustered | 1,016,278 | 995,258 | -21,020 |  |
| Sniffles2 population | clustered_sites_matched_by_sniffles | 531,699 | 522,405 | -9,294 |  |
| Sniffles2 population | matched_equal_carriers | 246,661 | 243,368 | -3,293 |  |
| Sniffles2 population | matched_sniffles_more_carriers | 106,351 | 104,384 | -1,967 |  |
| Sniffles2 population | matched_sniffles_fewer_carriers | 663,266 | 647,506 | -15,760 |  |
| Sniffles2 population | matched_carrier_pearson | 0.3282 | 0.3305 | +0.0023 |  |
| Sniffles2 population | matched_carrier_spearman | 0.3557 | 0.3583 | +0.0026 |  |
| Sniffles2 population | matched_carrier_calls_both | 27,016,068 | 26,465,086 | -550,982 |  |
| Sniffles2 population | matched_carrier_calls_sniffles_total | 34,451,218 | 33,682,623 | -768,595 |  |
| Sniffles2 population | matched_carrier_calls_clustered_total | 187,744,629 | 181,626,682 | -6,117,947 |  |
| Sniffles2 population | matched_mean_abs_carrier_difference | 158.8529 | 156.5861 | -2.2668 |  |
| Sniffles2 population | by_type_DEL_sniffles_sites_matched | 265896/267406 | 261985/263488 |  |  |
| Sniffles2 population | by_type_DUP_sniffles_sites_matched | 7871/7919 | 7610/7656 |  |  |
| Sniffles2 population | by_type_INS_sniffles_sites_matched | 741107/742915 | 724548/726354 |  |  |
| Sniffles2 population | by_type_INV_sniffles_sites_matched | 1404/1407 | 1115/1120 |  |  |
| release | files in release_manifest.tsv | 1,640 | 1,581 | -59 |  |
