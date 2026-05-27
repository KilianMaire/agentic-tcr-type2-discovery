# QC ingestion (B1)

Rapport régénéré par `python -m src.ingestion --qc-only`. Conformité
vérifiée via `src.common.schema.validate_obs` sur chaque `.h5ad` produit.

## pandisease_tcr_ref

Source: huARdb v2 / TCR-DeepInsight, Cell Discov 2025 (Zhejiang Univ + Tencent). DOI: 10.1038/s41421-025-00836-7.

Accession: 10.5281/zenodo.12741480. Plateforme: 10x 5' GEX+VDJ (intégré).

- cellules: 1142444
- gènes: 3000
- donneurs: 557 (huardb_101520_Okada_A, huardb_101520_Okada_B, huardb_101520_Okada_C, huardb_101520_Okada_D, huardb_107677, huardb_108050, huardb_108236, huardb_108245, huardb_108500, huardb_10k_BEAM-T_Human_A0201_CMV_Flu_Covid_spikein_5pv2, huardb_10k_BEAM-T_Human_A1101_EBV_spikein_5pv2, huardb_10k_BEAM-T_Human_A2402_EBV_CMV_spikein_5pv2, huardb_10k_PBMC_5pv2_nextgem_Chromium_X, huardb_18LN0078, huardb_18LN0104, huardb_18LN0110, huardb_18LN0132, huardb_19LN0144, huardb_19LN0178, huardb_19LN0193, ... (+537 autres))
- fraction TCR appariée: 1.0
- par tissu: {'': 1142444}
- par condition: {'': 1142444}
- conformité schéma: conforme

Notes d'harmonisation: RÔLE RECADRÉ par le coordinateur (2026-05-27): référence TCR CD4 à grande échelle, PAS un dataset type 2. Ne compte pas dans le go/no-go D2. Le dépôt Zenodo (huARdb v2, CC-BY 4.0) ne contient AUCUN compte brut (X = matrice intégrée log-normalisée, 3000 gènes HVG), d'où counts omis et counts_available=False, gex_processing=integrated_lognorm_hvg3000. AUCUNE condition asthme/allergie/dermatite parmi les 68 études (cancer/auto-immun/infection/IBD), donc condition laissée vide. AUCUN label Th2 natif (sous-types CD4: Cycling, IFNG+, TFH, Tm, Tn, Treg), label natif conservé dans obs['cell_subtype_native']; le programme type 2 est à dériver de novo par B2 (GATA3/IL4/IL5/IL13/IL1RL1/CCR4/CCR8 présents dans les HVG). Compartiment CD4 entier ingéré (cell_subtype_v3 = CD4+ *), pas de sous-échantillonnage (le signal de convergence vit dans la queue des clonotypes rares). study_name natif conservé. 2 cohortes (AML, Kawasaki) absentes du dépôt public (EGA).

## asthma_airway_rahimi

Source: Rahimi 2025, bioRxiv; publié Mucosal Immunol 2026 (MGH/Broad), BAL + brossage bronchique. DOI: 10.1101/2025.05.08.652962.

Accession: GSE297584. Plateforme: 10x 5' GEX+VDJ.

- cellules: 26264
- gènes: 24737
- donneurs: 6 (rahimi_L0010, rahimi_L0012, rahimi_L0020, rahimi_L0025, rahimi_L0031, rahimi_L0034)
- fraction TCR appariée: 0.6861
- par tissu: {'bal': 19901, 'bronchial_brush': 6363}
- par condition: {'nonallergic': 15700, 'allergic': 10564}
- conformité schéma: conforme

Notes d'harmonisation: objet construit depuis l'h5ad CD4 traité des auteurs (X log-normalisé) + comptes bruts réassemblés depuis les matrices CellRanger par échantillon. Doublets annotés exclus. specificity=unknown: les états Th2 sont définis transcriptionnellement (cluster natif 6. CD4T IL13, IL17RB), pas par dosage allergène-spécifique, caveat porté. tissue: bal (lavage bronchoalvéolaire) et bronchial_brush (brossage). 3 asthmatiques allergiques + 3 sains. DOI = preprint bioRxiv, version publiée Mucosal Immunol 2026 (mêmes accessions GSE297584/dbGaP). FASTQ bruts sous dbGaP phs004253 (accès contrôlé), non requis ici. Licence CC-BY-NC-ND (version publiée).

## canf_human

Source: Vandamme et Kinnunen 2021, J Allergy Clin Immunol. DOI: 10.1016/j.jaci.2021.11.018.

Statut: bloqué. Accession déclarée: NONE_IN_GEO.

template humain allergène-spécifique scTCR + GEX ciblé + phénotype FACS index. Téléchargeabilité incertaine, panel ciblé.

Data availability (vérifié par B1):

Vérifié 2026-05-27 (PMID 34863852). elink NCBI pubmed -> gds (GEO) et pubmed -> sra renvoient des linksets vides, aucun dépôt public lié. Texte data availability JACI non consultable (paywall ScienceDirect, pas de version PMC). GEX par panel ciblé (l'abstract parle de targeted gene expression analysis), pas de whole-transcriptome. Aucune accession inventée. Action coordinateur: demander les données à l'auteur correspondant (Tuure Kinnunen, UEF) ou vérifier les tables supplémentaires JACI. EGA accès contrôlé possible mais non confirmé. Bloqué côté B1.

## helminth_mouse

Source: Radtke 2022, eLife. DOI: 10.7554/eLife.74183.

Accession: GSE181342. Plateforme: 10x 5' GEX+VDJ.

- cellules: 6319
- gènes: 31053
- donneurs: 2 (nb_rep1, nb_rep2)
- fraction TCR appariée: 0.772
- par tissu: {'mln': 3974, 'lung': 2345}
- par condition: {'infected': 6319}
- conformité schéma: conforme

Notes d'harmonisation: donor_id encode le réplicat (rep1/rep2), pas un animal unique, les échantillons GEO sont des pools. Échantillon medLN_MLN (GEX seul, hashtag, GSM6211080-83) exclu de l'objet apparié faute de VDJ. specificity=unknown, tri 4get+ (rapporteur IL-4) et non dosage de spécificité antigénique.

## hdm_human_seumois

Source: Seumois 2020, Sci Immunol. DOI: 10.1126/sciimmunol.aba6087.

Accession: GSE146170. Plateforme: 10x 3' GEX (no VDJ).

- cellules: 42305
- gènes: 17100
- donneurs: 24 (seumois_1014, seumois_1016, seumois_1020, seumois_1175, seumois_1176, seumois_1178, seumois_1179, seumois_1196, seumois_1197, seumois_1198, seumois_1362, seumois_1437, seumois_1441, seumois_1442, seumois_1447, seumois_1448, seumois_1562, seumois_1565, seumois_1663, seumois_1838, ... (+4 autres))
- fraction TCR appariée: 0.0
- par tissu: {'blood': 42305}
- par condition: {'allergic': 27627, 'nonallergic': 14678}
- conformité schéma: conforme

Notes d'harmonisation: transcriptome seul, colonnes TCR vides et has_paired_tcr=False. specificity heuristique: TNEG -> bystander, TEFF/TH2/TREG -> specific (à revisiter par B3). condition mappée depuis diseasegroup natif (AR/AS_AL -> allergic, AS_NA/HC -> nonallergic), valeur native conservée dans obs['diseasegroup_native']. GSE146046 (donneur unique AS3E4d_4013) non ingéré, hors cohorte principale.

## celiac_dq2_sollid

Source: Sollid/Rossjohn, cœliaque HLA-DQ2, scTCR apparié. DOI: 10.1073/pnas.1914308117.

Statut: en attente. Accession déclarée: TODO_B4.

benchmark germline×MHC-II établi. Hors allergie, sert de point de comparaison méthodo, pas de résultat du coeur.

## ra_drb1_0401

Source: Sharma/Malmström/Kwok 2021, PR HLA-DRB1*04:01, cit-TNC. DOI: 10.1038/s41598-021-04291-8.

Statut: en attente. Accession déclarée: TODO_B4.

benchmark germline×MHC-II établi. Recoupe @Loh_2024 (groupe Rossjohn citrulline). Hors allergie.

## ad_skin_werfel

Source: Zhang/Werfel 2022, Allergy. AD vs psoriasis, peau + sang appariés. DOI: 10.1111/all.15486.

Statut: bloqué. Accession déclarée: EGAS00001007055.

Dermatite atopique humaine avec scTCR apparié, SCIENTIFIQUEMENT pertinent pour D2. Mais bloqué côté B1: dépôt EGA à accès contrôlé (Data Access Committee, demande à Yang Li), et seuls les fastq scRNA semblent déposés (contigs TCR non déposés publiquement). Pas d'ingestion programmatique. 12 échantillons, AD vs psoriasis, peau + sang.

Data availability (vérifié par B1):

Vérifié 2026-05-27 (PMID 35986602). Données brutes sur EGA, étude EGAS00001007055, dataset EGAD00001010106 (96 fastq.gz, 110 Go, 12 échantillons), accès contrôlé via Data Access Committee EGAC00001003129 (accès contrôlé, voir le data availability statement du papier). Le dataset EGA est décrit comme fastq scRNA-seq uniquement, les contigs/clonotypes TCR ne sont pas dans le dépôt public. Matrices traitées "sur demande" (serveur local CiiM). Aucun dépôt GEO/ArrayExpress/SRA/Zenodo. Texte data availability complet derrière paywall Wiley, non consultable. TCR apparié = OUI (analyse clonotypique), mais non ingérable sans demande DAC + demande séparée des données TCR. Action coordinateur si voulu: demande DAC.

## crswnp_sinus_xu

Source: Xu/Bachert/Zhang 2023, Clin Immunol. CRSwNP sévère, muqueuse sinusienne. DOI: 10.1016/j.clim.2023.109791.

Statut: bloqué. Accession déclarée: NONE_FOUND.

CRSwNP humain, design multi-omique 5' avec TCR/BCR VDJ (repertoires skewed en NP), donc scTCR apparié très probable. Mais bloqué: aucun dépôt public trouvable. Confirmation paired TRA+TRB et localisation du dépôt nécessitent le full text paywallé.

Data availability (vérifié par B1):

Vérifié 2026-05-27 (PMID 37769787). Aucune accession publique localisée: recherches GEO (gds), BioProject/SRA, et NGDC (GSA/OMIX/HRA/CRA/PRJCA) sans résultat correspondant. Europe PMC: hasData=N. Article closed-access ScienceDirect, pas de PMC ni copie OA, texte data availability non consultable. Données humaines chinoises possiblement sous dépôt contrôlé (HRA) ou sur demande (accès contrôlé, voir le data availability statement du papier). TCR apparié = probable mais non confirmé. Non ingérable par B1 tant que le dépôt n'est pas identifié.

## hif2a_th2_zou

Source: Zou/Zhang 2024, Immunity. HIF2α et polarisation Th2 stem-like. DOI: 10.1016/j.immuni.2024.11.001.

Statut: bloqué. Accession déclarée: NONE_FOUND.

PAS DE scTCR apparié = inutile pour D2 (le coordinateur l'a demandé noté). scRNA-seq CD4 humain (asthme/CRS) sans VDJ; étude surtout mécanistique souris (HIF2α/Epas1). Même si un dépôt était trouvé, l'absence de TCR le rend hors périmètre D2.

Data availability (vérifié par B1):

Vérifié 2026-05-27 (PMID 39609127). Aucun signal de répertoire TCR dans l'abstract, les termes MeSH, ni les mots-clés (seul "scRNA sequencing" présent; "TCR" apparaît comme voie de signalisation TCR-PI3K-AKT, pas comme séquençage de répertoire). Aucune accession GEO/SRA liée dans Europe PMC datalinks. GSE229875 trouvé mais vérifié comme une AUTRE étude (axe Epas1-Myl9/12, hypertension pulmonaire), NE PAS utiliser. Dépôt éventuel possiblement sous NGDC/GSA. Texte data availability STAR Methods derrière paywall Cell. Conclusion: pas de TCR apparié, dataset non pertinent pour D2.

## hdm_mouse_immgent

Source: ImmGenT 2025, bioRxiv preprint. DOI: 10.1101/2025.10.03.680350.

Statut: en attente. Accession déclarée: TODO_PENDING.

données non déposées à ce jour, ajouter si publiées. Débloquerait Q1a cross-allergène souris.

