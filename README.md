# A continually expanding collection of cancer genomics tools and data

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![PR's Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg?style=flat)](http://makeapullrequest.com) 

Please [contribute and get in touch](CONTRIBUTING.md)! See [MDmisc notes](https://github.com/mdozmorov/MDmisc_notes) for other programming and genomics-related notes.

# Table of contents
<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->


- [Drugs](#drugs)
  - [Synergy](#synergy)
- [Tools](#tools)
  - [Preprocessing](#preprocessing)
  - [Purity](#purity)
  - [Ploidy, CNVs](#ploidy-cnvs)
  - [Deconvolution](#deconvolution)
  - [BRCA](#brca)
  - [OvCa](#ovca)
  - [SCLC](#sclc)
  - [TCGA](#tcga)
  - [Integrative](#integrative)
- [Deep Learning](#deep-learning)
  - [Image analysis](#image-analysis)
  - [Image normalization methods](#image-normalization-methods)
- [Clonal analysis](#clonal-analysis)
- [Survival analysis](#survival-analysis)
  - [Methods to find best cutoff for survival](#methods-to-find-best-cutoff-for-survival)
- [Cancer driver genes](#cancer-driver-genes)
  - [Cancer gene signatures](#cancer-gene-signatures)
- [Cancer driver mutations](#cancer-driver-mutations)
- [Cancer mutational signatures](#cancer-mutational-signatures)
- [Databases](#databases)
  - [TCGA PanCancer](#tcga-pancancer)
  - [Pediatric](#pediatric)
  - [BRCA data](#brca-data)
- [PDX](#pdx)
- [Methylation](#methylation)
- [CRISPR](#crispr)
- [Misc](#misc)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->


## Drugs

- Review of deep learning methods for drug-target binding (DTB) prediction, drug-target affinity (DTA) and drug-target interactions (DTI) goals. Pre- and post-deep-learning methods. Network, graph-based methods, leveraging Alphafold predictions, transformer/attention architectures, Protein Language Models (PLMs, Table 1). Benchmark datasets (Table 2). Evaluation metrics. Case studies, using FragXsiteDTI, FusionDTA. [DT_Models.xlsx](DT_Models.xlsx) - Tables of chronological models and their properties, datasets, GitHub links. [Source](https://github.com/agmlcenter/Bioinformatics/tree/main/DrugTargetInteraction/Review). <details>
    <summary>Paper</summary>
    Debnath, Kusal, Pratip Rana, and Preetam Ghosh. “A Survey on Deep Learning for Drug-Target Binding Prediction: Models, Benchmarks, Evaluation, and Case Studies.” Briefings in Bioinformatics 26, no. 5 (2025): bbaf491. https://doi.org/10.1093/bib/bbaf491.
</details>

- <a name="sciduc">[scIDUC](https://osf.io/z9e2x/overview)</a> - predict therapeutic efficacies on the individual-cell basis by integrating scRNA-seq and bulk RNA-seq (NMF, CCA, k components in each). Embeddings of bulk RNA-seq data are used to construct a drug response regression model; coefficients are applied to scRNA-seq embeddings. Drug screen data from [CTRPv2](https://pharmacodb.ca/datasets/2), cancer RNA-seq from [DepMap](#depmap). Benchmarked against Beyondcells, CaDRReS-Sc. <details>
    <summary>Paper</summary>
    Zhang, Weijie, Danielle Maeser, Adam Lee, et al. “Integration of Pan-Cancer Cell Line and Single-Cell Transcriptomic Profiles Enables Inference of Therapeutic Vulnerabilities in Heterogeneous Tumors.” Cancer Research 84, no. 12 (2024): 2021–33. https://doi.org/10.1158/0008-5472.CAN-23-3005.
</details>

- <a name="drmref">[DRMref](https://ccsm.uth.edu/DRMref/)</a> - database of drug resistance using single-cell data. Drug resistance databases from bulk data: [DRESIS](http://dresis.idrblab.net/about), [CTR-DB](http://ctrdb.cloudna.cn/home), [CeDR Atlas](https://ngdc.cncb.ac.cn/cedr/home), [CREAMMIST](https://creammist.mtms.dev/), [CancerDR](http://crdd.osdd.net/raghava/cancerdr/). 42 single-cell datasets from 30 studies, 382 samples, 13 major cancer types, 26 cancer subtypes, 35 treatment regimens and 42 drugs. Resistance mechanisms, resistance-related differentially expressed genes (R-DEGs), enrichment analysis in hallmark / KEGG (Kyoto Encyclopedia of Genes and Genomes) / GO (Gene Ontology) pathways, the identification of microRNA, motif and transcription factors involved in resistant cells. The differences in cell composition, intra-tumor heterogeneity (ITH) and epithelial-mesenchymal transition (EMT) scores, cell-cell interactions, and differentially expressed genes between the resistant and sensitive groups. Browsing various categories and analysis types. [Downloads](https://ccsm.uth.edu/DRMref/download.html). <details>
    <summary>Paper</summary>
    Liu, Xiaona, Jiahao Yi, Tina Li, Jianguo Wen, Kexin Huang, Jiajia Liu, Grant Wang, Pora Kim, Qianqian Song, and Xiaobo Zhou. “DRMref: Comprehensive Reference Map of Drug Resistance Mechanisms in Human Cancer.” Nucleic Acids Research 52, no. D1 (2024): D1253–64. https://doi.org/10.1093/nar/gkad1087.
</details>

- Drug-target interaction (DTI) predictions using the Bidirectional Encoder Representations from Transformers (BERT) algorithm. 2.1M studies from PubMed (PubTator API). 512-token (word) sequences. Majority voting of five BERT models (BERT, SciBERT, BioBERT, BioMed-RoBERTa and BlueBERT). 99% accuracy using 10-fold CV. Other DTI resources: ChEMBL, BindingDB, PubChem, GtopDB, and DrugTargetCommons. [Predicted and integrated data download](https://dataset.drugtargetcommons.org/), text format. Main portal: [Drug Target Commons (DTC)](http://drugtargetcommons.fimm.fi/) - a crowd-sourcing platform to improve the consensus and use of drug-target interactions. <details>
    <summary>Paper</summary>
    Aldahdooh, Jehad, Markus Vähä-Koskela, Jing Tang, and Ziaurrehman Tanoli. “Using BERT to Identify Drug-Target Interactions from Whole PubMed.” BMC Bioinformatics 23, no. 1 (2022): 245. https://doi.org/10.1186/s12859-022-04768-x.
</details>

- <a name="oncopredict">[oncoPredict](https://github.com/maese005/oncoPredict)</a> - R package for drug response prediction from cell line screening data. Incorporates three methodologies: (1) correct for general levels of drug sensitivity to enable drug-specific biomarker discovery, (2) predict clinical drug response in patients and (3) associate these predictions with clinical features to perform in vivo drug biomarker discovery. Two methods for biomarkers identification: 1) imputed drug-wide association study (IDWAS), identifies biomarkers directly in clinical data based on associations of predicted drug sensitivity with copy number variation (CNV) and other somatic mutation data. 2) performs biomarker discovery directly in the cell line dataset and aims at identifying drug-specific biomarkers after accounting for variability in general levels of drug sensitivity (GLDS). [Data](https://osf.io/c6tfx/overview). <details>
    <summary>Paper</summary>
    Maeser, Danielle, Robert F Gruener, and Rong Stephanie Huang. “oncoPredict: An R Package for Predicting in Vivo or Cancer Patient Drug Response and Biomarkers from Cell Line Screening Data.” Briefings in Bioinformatics 22, no. 6 (2021): bbab260. https://doi.org/10.1093/bib/bbab260.
</details>

- <a name="shinydepmap">[shinyDepMap](https://labsyspharm.shinyapps.io/depmap/)</a> - a tool to identify targetable cancer genes and their functional connections from Cancer Dependency Map data. Combines CRISPR and shRNA data to determine, for each gene, the growth reduction caused by knockout/knockdown and the selectivity of this effect across cell lines. Two new measures: the degree to which loss of the gene reduces cell growth in sensitive lines (‘efficacy’), and the degree to which its essentiality varies across lines (‘selectivity’). Clusters (tSNE+DBSCAN, robustified with ECHODOTS procedure) genes with similar dependencies across 423 cell lines, revealing functional relationships. Can be used to (1) predict the efficacy and selectivity of drugs targeting particular genes; (2) identify maximally sensitive cell lines for testing a drug; (3) target hop, that is, navigate from an undruggable protein with the desired selectivity profile, such as an activated oncogene, to more druggable targets with a similar profile; and (4) identify novel pathways driving cancer cell growth and survival. Examples of functionality. [Data](https://elifesciences.org/articles/57116#data) - dependency scores, efficacy, selectivity measures for protein-coding genes across cell lines. [GitHub](https://github.com/kenichi-shimada/shinyDepMap). <details>
    <summary>Paper</summary>
    Shimada, Kenichi, John A Bachman, Jeremy L Muhlich, and Timothy J Mitchison. “ShinyDepMap, a Tool to Identify Targetable Cancer Genes and Their Functional Connections from Cancer Dependency Map Data.” eLife 10 (February 8, 2021): e57116. https://doi.org/10.7554/eLife.57116.
</details>

- <a name="cppa">[Cancer Perturbed Proteomics data](https://bioinformatics.mdanderson.org/public-software/cppa/)</a> - Protein responses to drug perturbations across cancer cell lines. Approx. 210 clinically relevant proteins. A systematic map of protein-drug connectivity. [Download](https://tcpaportal.org/cppa/#/download). <details>
    <summary>Paper</summary>
    Zhao, Wei, Jun Li, Mei-Ju M. Chen, Yikai Luo, Zhenlin Ju, Nicole K. Nesser, Katie Johnson-Camacho, et al. “Large-Scale Characterization of Drug Responses of Clinically Relevant Proteins in Cancer Cell Lines.” Cancer Cell 38, no. 6 (2020): 829–843.e4. https://doi.org/10.1016/j.ccell.2020.10.008.
</details>

- <a name="cdgnet">[CDGnet](http://epiviz.cbcb.umd.edu/shiny/CDGnet/)</a> - targeted therapies recommendation system. Input - text file with molecular alterations. Integrating them with KEGG pathways, FDA-approved drugs, DailyMed, DrugBank, PubChem. Four drug prioritization categories: indication for the same cancer type, different type, pathway-guided, relevant in other cancer types. [GitHub](https://github.com/SiminaB/CDGnet/). Similar functionality - [PreMedKB](http://www.fudan-pgx.org/premedkb/index.html#/home). <details>
    <summary>Paper</summary>
    Kancherla, Jayaram, Shruti Rao, Krithika Bhuvaneshwar, et al. “Evidence-Based Network Approach to Recommending Targeted Cancer Therapies.” JCO Clinical Cancer Informatics 4 (2020): 71–88. https://doi.org/10.1200/CCI.19.00097.
</details>

- <a name="prism">[The PRISM drug repurposing resource](https://depmap.org/repurposing)</a> - a public resource containing the growth-inhibitory activity of 4,518 drugs tested across 578 human cancer cell lines. Uses PRISM (profiling relative inhibition simultaneously in mixtures), a molecular barcoding method, to screen drugs against cell lines in pools. Correlates well with [GDSC](#cancerrxgene), CTD. [GitHub](https://github.com/broadinstitute/repurposing). <details>
    <summary>Paper</summary>
    Corsello, Steven M., Rohith T. Nagari, Ryan D. Spangler, et al. “Discovering the Anticancer Potential of Non-Oncology Drugs by Systematic Viability Profiling.” Nature Cancer 1, no. 2 (2020): 235–48. https://doi.org/10.1038/s43018-019-0018-6.
</details>

- <a name="ttd">[TTD](http://db.idrblab.net/ttd/)</a> (Therapeutic Target Database) - contains 1) target-regulating miRNAs and TFs, 2) target-interacting proteins, and 3) patented agents and their targets. Uses ICD-11 codes, support for ICD-9 and ICD-10 remains. Also includes COVID-19 target and drug database. [Data downloads](http://db.idrblab.net/ttd/full-data-download), full and subsets. [Mirror 2](http://db.idrblab.org/ttd/), [Mirror 3](http://bidd.nus.edu.sg/group/ttd/ttd.asp) <details>
    <summary>Paper</summary>
    Wang, Yunxia, Song Zhang, Fengcheng Li, Ying Zhou, Ying Zhang, Zhengwen Wang, Runyuan Zhang, et al. “Therapeutic Target Database 2020: Enriched Resource for Facilitating Research and Early Development of Targeted Therapeutics.” Nucleic Acids Research 48, no. D1 (2020): D1031–41. https://doi.org/10.1093/nar/gkz981.
</details>

- <a name="cellminercdb">[CellMinerCDB](https://discover.nci.nih.gov/cellminercdb/)</a> - genomics (gene expression, mutations, copy number, methylation, and protein expression) and pharmacogenomics (drug responses and genomics interplay) analyses of cancer cell lines. Integrates NCI-60, [GDSC](#cancerrxgene), [CCLE](#ccle), [CTRP](#ctrp), and NCI-SCLC databases built on top of `rcellminer` R package. Correlation and multivariate analyses. Tissue-specific analysis. [10m video tutorial](https://youtu.be/XljXazRGkQ8) <details>
    <summary>Paper</summary>
    Rajapakse, Vinodh N., Augustin Luna, Mihoko Yamade, Lisa Loman, Sudhir Varma, Margot Sunshine, Francesco Iorio, et al. “CellMinerCDB for Integrative Cross-Database Genomics and Pharmacogenomics Analyses of Cancer Cell Lines.” iScience 10 (2018): 247–64. https://doi.org/10.1016/j.isci.2018.11.029.
</details>

- <a name="open-targets">[The Open Targets Platform](https://platform.opentargets.org/)</a> - a database of ranked target-disease associations for drug target identification. Integrates genetics, genomics, transcriptomics, drugs, animal models, literature. Download, API access. SLAPenrich, PROGENy pathway enrichments based on mutation signatures. Integration of many cancer biomarker datasets, protein-protein interactions, RNA and protein expression. <details>
    <summary>Paper</summary>
    Carvalho-Silva, Denise, Andrea Pierleoni, Miguel Pignatelli, ChuangKee Ong, Luca Fumis, Nikiforos Karamanis, Miguel Carmona, et al. “Open Targets Platform: New Developments and Updates Two Years On.” Nucleic Acids Research 47, no. D1 (January 8, 2019): D1056–65. https://doi.org/10.1093/nar/gky1133.
</details>

- <a name="dgb">[DGB](http://amp.pharm.mssm.edu/DGB/)</a> - Drug Gene Budger, small molecule prioritization using LINCS L1000, CMap, GEO, CREEDS. Output - drugs that up- or downregulate the selected gene, stratified per database. <details>
    <summary>Paper</summary>
    Wang, Zichen, Edward He, Kevin Sani, Kathleen M Jagodnik, Moshe C Silverstein, and Avi Ma’ayan. “Drug Gene Budger (DGB): An Application for Ranking Drugs to Modulate a Specific Gene Based on Transcriptomic Signatures.” Bioinformatics 35, no. 7 (2019): 1247–48. https://doi.org/10.1093/bioinformatics/bty763.
</details>

- <a name="gda">[GDA](http://gda.unimore.it/)</a> - Genomics and Drugs integrated Analysis. The Genomics and Drugs integrated Analysis portal (GDA) is a web-based tool that combines NCI60 uniquely large number of drug sensitivity data with [CCLE](#ccle) and NCI60 gene mutation and expression profiles. Gene-to-drug and reverse analysis. <details>
    <summary>Paper</summary>
    Caroli, Jimmy, Giovanni Sorrentino, Mattia Forcato, Giannino Del Sal, and Silvio Bicciato. “GDA, a Web-Based Tool for Genomics and Drugs Integrated Analysis.” Nucleic Acids Research 46, no. W1 (2018): W148–56. https://doi.org/10.1093/nar/gky434.
</details>

- <a name="care">[CARE](http://care.dfci.harvard.edu/)</a> - biomarker identification from interactions of drug target genes with other genes. Multivariate linear modeling with interaction term. Illustrative example of interaction of BRAF mutation and EGFR expression. Sample separation by gene expression correlation with CARE score better predicts survival. Comparison with correlation, elastic net, support vector regression. [Download](http://care.dfci.harvard.edu/download/), nls_logsig tool to compute AUC for dose curves. <details>
    <summary>Paper</summary>
    Jiang, Peng, Winston Lee, Xujuan Li, Carl Johnson, Jun S. Liu, Myles Brown, Jon Christopher Aster, and X. Shirley Liu. “Genome-Scale Signatures of Gene Interaction from Compound Screens Predict Clinical Efficacy of Targeted Cancer Therapies.” Cell Systems 6, no. 3 (2018): 343–354.e5. https://doi.org/10.1016/j.cels.2018.01.009.
</details>

- <a name="dgidb">[DGIdb](http://www.dgidb.org/)</a> - drug-gene interaction database integrating 30 sources. [API access](http://dgidb.org/api). [Downloads in text format](http://dgidb.org/downloads). R/Bioconductor [rDGIdb package](https://bioconductor.org/packages/rDGIdb/). <details>
    <summary>Paper</summary>
    Cotto, Kelsy C, Alex H Wagner, Yang-Yang Feng, Susanna Kiwala, Adam C Coffman, Gregory Spies, Alex Wollam, Nicholas C Spies, Obi L Griffith, and Malachi Griffith. “DGIdb 3.0: A Redesign and Expansion of the Drug–Gene Interaction Database.” Nucleic Acids Research 46, no. D1 (2018): D1068–73. https://doi.org/10.1093/nar/gkx1143.
</details>

- <a name="oncokb">[OncoKB](http://oncokb.org)</a> - cancer gene-drug database, different levels of evidence, fully downloadable. [API access](https://www.oncokb.org/apiAccess). <details>
    <summary>Paper</summary>
    Chakravarty, Debyani, Jianjiong Gao, Sarah M. Phillips, Ritika Kundra, Hongxin Zhang, Jiaojiao Wang, Julia E. Rudolph, et al. “OncoKB: A Precision Oncology Knowledge Base.” JCO Precision Oncology 1 (2017): 1–16. https://doi.org/10.1200/PO.17.00011.
</details>

- <a name="pharmacodb">[PharmacoDB](https://pharmacodb.pmgenomics.ca/)</a> - A database to mine cancer pharmacogenomics datasets. Guide to the database. [Data download and Docker image](https://pharmacodb.pmgenomics.ca/download). [GitHub](https://github.com/bhklab/PharmacoDB) <details>
    <summary>Paper</summary>
    Smirnov, Petr, Victor Kofia, Alexander Maru, Mark Freeman, Chantal Ho, Nehme El-Hachem, George-Alexandru Adam, Wail Ba-alawi, Zhaleh Safikhani, and Benjamin Haibe-Kains. “PharmacoDB: An Integrative Database for Mining in Vitro Anticancer Drug Screening Studies.” Nucleic Acids Research 46, no. D1 (2018): D994–1002. https://doi.org/10.1093/nar/gkx911.
</details>

- <a name="drug-repurposing-hub">[Drug Repurposing Hub](https://clue.io/repurposing#download-data)</a> - drugs with targets, manually curated, experimentally validated. Data, drugs and targets. <details>
    <summary>Paper</summary>
    Corsello, Steven M, Joshua A Bittker, Zihan Liu, Joshua Gould, Patrick McCarren, Jodi E Hirschman, Stephen E Johnston, et al. “The Drug Repurposing Hub: A next-Generation Drug Library and Information Resource.” Nature Medicine 23, no. 4 (2017): 405–8. https://doi.org/10.1038/nm.4306.
</details>

- <a name="pmkb">[PMKB](https://pmkb.weill.cornell.edu/)</a> - The Precision Medicine Knowledgebase is a project of the Englander Institute for Precision Medicine (EIPM) at Weill Cornell Medicine. [API access](https://pmkb.weill.cornell.edu/api/index.html). [Download](https://pmkb.weill.cornell.edu/about). <details>
    <summary>Paper</summary>
    Huang, Linda, Helen Fernandes, Hamid Zia, et al. “The Cancer Precision Medicine Knowledge Base for Structured Clinical-Grade Mutations and Interpretations.” Journal of the American Medical Informatics Association 24, no. 3 (2017): 513–19. https://doi.org/10.1093/jamia/ocw148.
</details>

- <a name="ctrp">[CTRP](https://portals.broadinstitute.org/ctrp/)</a> - The Cancer Therapeutics Response Portal (CTRP) links genetic, lineage, and other cellular features of cancer cell lines to small-molecule sensitivity with the goal of accelerating discovery of patient-matched cancer therapeutics. <details>
    <summary>Paper</summary>
    Rees, Matthew G., Brinton Seashore-Ludlow, Jaime H. Cheah, et al. “Correlating Chemical Sensitivity and Basal Gene Expression Reveals Mechanism of Action.” Nature Chemical Biology 12, no. 2 (2016): 109–16. https://doi.org/10.1038/nchembio.1986.

    Seashore-Ludlow, Brinton, Matthew G. Rees, Jaime H. Cheah, et al. “Harnessing Connectivity in a Large-Scale Small-Molecule Sensitivity Dataset.” Cancer Discovery 5, no. 11 (2015): 1210–23. https://doi.org/10.1158/2159-8290.CD-15-0235.
</details>

- <a name="dsigdb">[DSigDB](http://dsigdb.tanlab.org/DSigDBv1.0/)</a> - drug-gene signature database. D1 (approved drugs), D2 (kinase inhibitors), D3 (perturbagen signatures), D4 (computational predictions). [Download](http://dsigdb.tanlab.org/DSigDBv1.0/download.html). <details>
    <summary>Paper</summary>
    Yoo, Minjae, Jimin Shin, Jihye Kim, Karen A. Ryall, Kyubum Lee, Sunwon Lee, Minji Jeon, Jaewoo Kang, and Aik Choon Tan. “DSigDB: Drug Signatures Database for Gene Set Analysis.” Bioinformatics 31, no. 18 (2015): 3069–71. https://doi.org/10.1093/bioinformatics/btv313.
</details>

- Multi-omics profiling of drug response (90 compounds) in 84 human breast cancer cell lines. RNA-seq is the most predictive, omics measures correlate. DNA copy number (Affymetrix SNP6 - EGA accessions [EGAS00000000059](https://ega-archive.org/studies/EGAS00000000059) and [EGAS00001000585](https://ega-archive.org/studies/EGAS00001000585)), mRNA expression (Affymetrix U133A and Exon 1.0 ST array - ArrayExpress accessions [E-TABM-157](https://www.ebi.ac.uk/arrayexpress/experiments/E-TABM-157/) and [E-MTAB-181](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-181/)), transcriptome sequence (RNAseq - Gene Expression Omnibus (GEO) accession [GSE48216](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48216)), promoter methylation (Illumina Methylation27 BeadChip - GEO accession [GSE42944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42944)), protein abundance (Reverse Protein Lysate Array - Additional file 2), and mutation status (Exome-Seq - GEO accession [GSE48216](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48216)). [Supplementary material](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2013-14-10-r110#Sec16): Supplementary Table 1: Overview of 84 cell lines with subtype information and available data. -log10 (GI50) values for 90 therapeutic compounds are provided for 70/84 cell lines included in all analyses. Supplementary Table 2: Processed Reverse Protein Lysate Array (RPPA) intensity data for 70 (phospho)proteins with fully validated antibodies in 49 cell lines. See Supplementary Methods for data processing details. Supplementary Table 11: Omics signatures for the 22 compounds (ranked genes). <details>
    <summary>Paper</summary>
    Daemen, Anneleen, Obi L Griffith, Laura M Heiser, Nicholas J Wang, Oana M Enache, Zachary Sanborn, Francois Pepin, et al. “Modeling Precision Treatment of Breast Cancer.” Genome Biology 14, no. 10 (2013): R110. https://doi.org/10.1186/gb-2013-14-10-r110.
</details>

- <a name="cancerrxgene">[CancerRxGene](http://www.cancerrxgene.org/)</a> - Drug-gene targets. Lots of drug sensitivity information. <details>
    <summary>Paper</summary>
    Yang, Wanjuan, Jorge Soares, Patricia Greninger, Elena J. Edelman, Howard Lightfoot, Simon Forbes, Nidhi Bindal, et al. “Genomics of Drug Sensitivity in Cancer (GDSC): A Resource for Therapeutic Biomarker Discovery in Cancer Cells.” Nucleic Acids Research 41, no. D1 (2013): D955–61. https://doi.org/10.1093/nar/gks1111.
</details>

- <a name="oncopharmadb">[oncoPharmaDB](https://github.com/sigven/oncoPharmaDB)</a> - R package providing a dataset and method to query targeted and non-targeted cancer drugs, including comprehensive annotations per target, drug mechanism-of-action, approval dates, clinical trial phases for various indications etc.

### Synergy

- Review of drug synergy methods. Loewe additive model (Dose Equivalence Principle, DEP), Bliss independence model (Multiplicative Survival Principle, MSP), Highest Single Agent (HSA) model. Extensions by Chou and Talalay. Figure 1 - development timeline, the majority of synergy studies do not mention methods. Table 1 - comparison of drug synergy models, references, tools. Minimalistic/optimized sampling schemes. Comparison of [SynergyFinder](#synergyfinder) and [Combenefit](#combenefit) (both use Bliss model), various metrics, DREAM challenge results - results are different, models also diverge for higher-order interactions. [GitHub](https://github.com/QuLab-VU/TIPS_Review_2020) - Code to reproduce analyses. <details>
    <summary>Paper</summary>
    Meyer, Christian T., David J. Wooten, Carlos F. Lopez, and Vito Quaranta. “Charting the Fragmented Landscape of Drug Synergy.” Trends in Pharmacological Sciences 41, no. 4 (April 2020): 266–80. https://doi.org/10.1016/j.tips.2020.01.011.
</details>

- Review of drug synergy prediction methods. Description of main models, Loewe additivity, Bliss independence, Combinatorial Index, others. [Table 1](https://www.sciencedirect.com/science/article/pii/S1359644615003438#tbl0005) - drug synergy studies, techniques. [Table 2](https://www.sciencedirect.com/science/article/pii/S1359644615003438#tbl0010) - data sources of drug combination screens, public, e.g., [NCATS matrix](https://tripod.nih.gov/matrix-client/). [Table 4](https://www.sciencedirect.com/science/article/pii/S1359644615003438#tbl0020) - software, commercial and free. <details>
    <summary>Paper</summary>
    Bulusu, Krishna C., Rajarshi Guha, Daniel J. Mason, Richard P.I. Lewis, Eugene Muratov, Yasaman Kalantar Motamedi, Murat Cokol, and Andreas Bender. “Modelling of Compound Combination Effects and Applications to Efficacy and Toxicity: State-of-the-Art, Challenges and Perspectives.” Drug Discovery Today 21, no. 2 (February 2016): 225–38. https://doi.org/10.1016/j.drudis.2015.09.003.
</details>

- ML models (random forest, elastic net, neural network) for predictions of the relative growth inhibition (sensitivity predictions instead of classical synergy scores) for multi-drug combinations. Limitations of synergy scores (Loewe, Bliss, HSA, ZIP). CMax viability measure, a relative viability after treatment with the drug's CMax concentration. Tested four input types, 1) OneHot (256-dimensional encoding where each feature corresponds to the 256 drugs), 2) OneHotTar, additionally includes 290 features representing drug target molecules, 3) MACCS, 162-dimensional molecular access system fingerprint, 4) PhysChem, 183 physicochemical properties, such as molecular weight, number of valence electrons. Best performer - random forest with MACCS fingerprints. Data from [GDSC](#cancerrxgene) (Genomics of Drug Sensitivity in Cancer), [DrugCombDb](#drugcombdb), others, summarized across 947 cell lines, 265 drugs, and 9,535 drug combinations. [GitHub](https://github.com/unisb-bioinf/Drug_Combination_Sensitivity_Prediction) <details>
    <summary>Paper</summary>
    Eckhart, Lea, Kerstin Lenhof, Lutz Herrmann, Lisa-Marie Rolli, and Hans-Peter Lenhof. “How to Predict Effective Drug Combinations – Moving beyond Synergy Scores.” iScience 28, no. 6 (2025): 112622. https://doi.org/10.1016/j.isci.2025.112622.
</details>

- <a name="synergyfinder">[SynergyFinder](https://synergyfinder.fimm.fi)</a> - web app for drug synergy analysis of multi-drug combinations (2 or more). Loewe, Bliss, HSA, ZIP, [MuSyC](#musyc) metrics, a consensus synergy score. Input: dose-response matrix or table of %inhibition or %viability. Outlier detection (composite NMF method), visualization. Replicate, multi-sample analysis support. [R/Bioconductor package](https://bioconductor.org/packages/synergyfinder/), [GitHub](https://github.com/IanevskiAleksandr/SynergyFinder). <details>
    <summary>Paper</summary>
    Ianevski, Aleksandr, Anil K. Giri, and Tero Aittokallio. “SynergyFinder 3.0: An Interactive Analysis and Consensus Interpretation of Multi-Drug Synergies across Multiple Samples.” Nucleic Acids Research 50, no. W1 (2022): W739–43. https://doi.org/10.1093/nar/gkac382.

    Ianevski, Aleksandr, Liye He, Tero Aittokallio, and Jing Tang. “SynergyFinder: A Web Application for Analyzing Drug Combination Dose-Response Matrix Data.” Bioinformatics 33, no. 15 (2017): 2413–15. https://doi.org/10.1093/bioinformatics/btx162.
</details>

- <a name="gdsc-combinations">[Genomics of Drug Sensitivity in Cancer](https://gdsc-combinations.depmap.sanger.ac.uk/)</a> - Drug Synergy in breast, colon, pancreatic cancers. Synergy is rare. In breast cancer, Navitoclax + Alisertib/Tozasertib/ZM447439 (all AURK inhibitors) is the most synergistic. [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/) - information about cancer cell lines. [Downloads from GDSC2](https://gdsc-combinations.depmap.sanger.ac.uk/downloads) and [Figshare 1](https://doi.org/10.6084/m9.figshare.16843597), [Figshare 2](https://figshare.com/articles/dataset/Anchored_screen_glossary_file/16895371). <details>
    <summary>Paper</summary>
    Jaaks, Patricia, Elizabeth A. Coker, Daniel J. Vis, Olivia Edwards, Emma F. Carpenter, Simonetta M. Leto, Lisa Dwane, et al. “Effective Drug Combinations in Breast, Colon and Pancreatic Cancer Cells.” Nature 603, no. 7899 (March 3, 2022): 166–73. https://doi.org/10.1038/s41586-022-04437-2.
</details>

- <a name="musyc">[MuSyC](https://musyc.lolab.xyz)</a> - a consensus framework for multi-drug synergy analysis, distinguishes different synergy types (potency, efficacy, cooperativity). A mass-action-based formalism to quantify drug synergy principles and map common frameworks (Dose Equivalence Principle (Loewe), Multiplicative Survival Principle (Bliss), Combinatorial Index (Chou&Talalay), Highest Single Agent, Effective Dose, ZIP, BRAID, Hill PDE, the General Pharmacodynamic Interaction model) onto a unified synergy landscape. Description of each framework (also, Supplementary) and how MuSyC satisfies either under certain conditions. Mixing potency and efficacy masks synergistic interactions. MSP/DEP-based frameworks are biased, the highly cited CI model has two errors. Demonstrated on five drug screening datasets that in some cases synergy predictions are contradictory/wrong (code and data to reproduce are available on [BitBucket](https://bitbucket.org/meyerct1/musyc_theory/src/master/)). Interactive Jupyter notebook on [GitHub](https://github.com/djwooten/natcomms-musyc2021/). [Web interface](https://musyc.lolab.xyz), [Supplementary material](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-021-24789-z/MediaObjects/41467_2021_24789_MOESM1_ESM.pdf) describes data format and usage. <details>
    <summary>Paper</summary>
    Wooten, David J., Christian T. Meyer, Alexander L. R. Lubbock, Vito Quaranta, and Carlos F. Lopez. “MuSyC Is a Consensus Framework That Unifies Multi-Drug Synergy Metrics for Combinatorial Drug Discovery.” Nature Communications 12, no. 1 (December 2021): 4607. https://doi.org/10.1038/s41467-021-24789-z.
</details>

- <a name="drugcomb">[drugcomb.org](https://drugcomb.org/)</a> - the results of drug combination screening studies for a large variety of cancer cell lines. <details>
    <summary>Paper</summary>
    Zheng, Shuyu, Jehad Aldahdooh, Tolou Shadbahr, et al. “DrugComb Update: A More Comprehensive Drug Sensitivity Data Repository and Analysis Portal.” Nucleic Acids Research 49, no. W1 (2021): W174–84. https://doi.org/10.1093/nar/gkab438.

    Zagidullin, Bulat, Jehad Aldahdooh, Shuyu Zheng, et al. “DrugComb: An Integrative Cancer Drug Combination Data Portal.” Nucleic Acids Research 47, no. W1 (2019): W43–51. https://doi.org/10.1093/nar/gkz337.
</details>

- <a name="drugcombdb">[DrugCombDb](http://drugcombdb.denglab.org/)</a> - Combinatorial drug database. Integration of three high-throughput screening studies, literature mining, other databases. Zero Interaction Potency (ZIP) model to quantify synergy/antagonism ([SynergyFinder](#synergyfinder) tool). Min-max normalized to 0-1 range. <details>
    <summary>Paper</summary>
    Liu, Hui, Wenhao Zhang, Bo Zou, Jinxian Wang, Yuanyuan Deng, and Lei Deng. “DrugCombDB: A Comprehensive Database of Drug Combinations toward the Discovery of Combinatorial Therapy.” Nucleic Acids Research 48, no. D1 (2020): D871–81. https://doi.org/10.1093/nar/gkz1007.
</details>

- Cross design for drug synergy and sensitivity testing, allows either drug to span over multiple doses while the concentration of the other (background) drug is fixed at its IC50 concentration. [CSS](https://github.com/amalyutina/CSS), a drug combination sensitivity score from the drug combination dose-response curves (can be predicted from drug properties, elastic net). S synergy score, the difference between the drug combination and the single drug dose-response curves, assuming the reference model as the sum, the maximal and the mean of the AUCs for the monotherapy drug responses. Four-parameter log-logistic function to fit the dose-response curve for a concentration x of the foreground drug, AUC calculation, CSS_{1,2}=100AUC_{1,2}, CSS=mean(CSS_{1,2}). Benchmarked on the O'Neil's dataset that includes 22,737 drug combinations that involve 38 drugs and 39 cancer cell lines from 7 tissue types. Compared with Highest Single Agent (HSA), Bliss, Loewe, ZIP scores ([synergyfinder](#synergyfinder) R package). [GitHub](https://github.com/amalyutina/CSS) with scripts to calculate CSS. <details>
    <summary>Paper</summary>
    Malyutina, Alina, Muntasir Mamun Majumder, Wenyu Wang, Alberto Pessia, Caroline A. Heckman, and Jing Tang. “Drug Combination Sensitivity Scoring Facilitates the Discovery of Synergistic and Efficacious Drug Combinations in Cancer.” Edited by James Gallo. PLOS Computational Biology 15, no. 5 (May 20, 2019): e1006752. https://doi.org/10.1371/journal.pcbi.1006752.
</details>

- [Synergy interactive heatmap](http://www.cmtlab.org:3000/combo_app.html) of a large drug combination screen (108 drugs, 40 cell lines, two concentrations). Bliss independence model description, statistics. Bliss-based linear model (log of the Bliss model) to evaluate viabilities for individual drugs. [GitHub](https://github.com/arnaudmgh/synergy-screen) - Code to reproduce the analysis. [CSV](https://raw.githubusercontent.com/arnaudmgh/synergy-screen/master/data/rawscreen.csv) - Raw data. <details>
    <summary>Paper</summary>
    Amzallag, Arnaud, Sridhar Ramaswamy, and Cyril H. Benes. “Statistical Assessment and Visualization of Synergies for Large-Scale Sparse Drug Combination Datasets.” BMC Bioinformatics 20, no. 1 (2019): 83. https://doi.org/10.1186/s12859-019-2642-7.
</details>

- <a name="bigl">[BIGL](https://cran.r-project.org/web/packages/BIGL/)</a> - extension of Loewe model for detecting synergistic effect of drug treatment. Heatmap of combinatorial synergy of main drugs. <details>
    <summary>Paper</summary>
    Van der Borght, Koen, Annelies Tourny, Rytis Bagdziunas, Olivier Thas, Maxim Nazarov, Heather Turner, Bie Verbist, and Hugo Ceulemans. “BIGL: Biochemically Intuitive Generalized Loewe Null Model for Prediction of the Expected Combined Effect Compatible with Partial Agonism and Antagonism.” Scientific Reports 7, no. 1 (2017): 17935. https://doi.org/10.1038/s41598-017-18068-5.
</details>

- <a name="deepsynergy">[DeepSynergy](http://www.bioinf.jku.at/software/DeepSynergy/)</a> - predicting drug synergy in cancer using neural networks. Uses chemical (three types) and genomic (gene expression, Affy arrays) information as input (concatenated). Uses [Merck dataset](https://doi.org/10.1158/1535-7163.mct-15-0843), 23,062 samples, 583 combinations, 39 human cancer cell lines derived from 7 tissue types, 38 drugs. A normalization strategy (tanh) and conical layers architecture (two layers, 8192 and 4096 neurons, RELU between layers, linear activation for the output layer, relatively small training rate). Trained on Loewe additive values calculated using [Combenefit](#combenefit). Outperforms GBM, RF, SVM, and Elastic Nets as measured by MSE and other metrics (cross-validation). [GitHub](https://github.com/KristinaPreuer/DeepSynergy) - Jupyter notebook for data normalization and cross validation. [Web interface](http://shiny.bioinf.jku.at/DeepSynergy/). <details>
    <summary>Paper</summary>
    Preuer, Kristina, Richard PI Lewis, Sepp Hochreiter, Andreas Bender, Krishna C. Bulusu, and Günter Klambauer. “DeepSynergy: Predicting Anti-Cancer Drug Synergy with Deep Learning.” Bioinformatics 34, no. 9 (2018): 1538–46. https://doi.org/10.1093/bioinformatics/btx806.
</details>

- <a name="combenefit">[Combenefit](https://sourceforge.net/projects/combenefit/)</a> - Matlab tool for synergy analysis. Includes Loewe, Bliss, Highest Single Agent (HSA) models. <details>
    <summary>Paper</summary>
    Di Veroli, Giovanni Y., Chiara Fornari, Dennis Wang, Séverine Mollard, Jo L. Bramhall, Frances M. Richards, and Duncan I. Jodrell. “Combenefit: An Interactive Platform for the Analysis and Visualization of Drug Combinations.” Bioinformatics 32, no. 18 (September 15, 2016): 2866–68. https://doi.org/10.1093/bioinformatics/btw230.
</details>

- <a name="dcdb">[DCDB](http://public.synergylab.cn/dcdb/index.jsf)</a> - Drug combination database, drugs, combinations, targets. Drug interactions are divided into pharmacodynamic and pharmacokinetic interactions, further subdivided into four types each. 1363 drug combinations, 806 small compounds and 98 biotech drugs, 814 drug targets. Not updated since 2014. [Download](http://public.synergylab.cn/dcdb/download.jsf) as plain text. <details>
    <summary>Paper</summary>
    Liu, Yanbin, Qiang Wei, Guisheng Yu, Wanxia Gai, Yongquan Li, and Xin Chen. “DCDB 2.0: A Major Update of the Drug Combination Database.” Database 2014 (2014): bau124. https://doi.org/10.1093/database/bau124.
</details>

## Tools

### Preprocessing

- <a name="ctat">[The Trinity Cancer Transcriptome Analysis Toolkit (CTAT)](https://github.com/NCIP/Trinity_CTAT/wiki)</a> aims to provide tools for leveraging RNA-Seq to gain insights into the biology of cancer transcriptomes. Bioinformatics tool support is provided for mutation detection, fusion transcript identification, de novo transcript assembly of cancer-specific transcripts, lncRNA classification, and foreign transcript detection (viruses, microbes). [ctat-mutations](https://github.com/NCIP/ctat-mutations) - Mutation detection using GATK4 best practices and latest RNA editing filters resources. Works with both hg38 and hg19.

- <a name="cacao">[cacao](https://github.com/sigven/cacao)</a> - Callable Cancer Loci - assessment of sequencing coverage for actionable and pathogenic loci in cancer, example of QC report. Data: BED files for cancer loci from ClinVar, CIViC, cancerhotspots. 

- <a name="fragcounter">[fragCounter](https://github.com/mskilab-org/fragCounter)</a> - correct whole genome or targeted sequencing data for GC and mappability bias (loess regression of read count by GC and mappability scores). Segmentation is done by circular binary segmentation (CBS) algorithm after getting tumor/normal ratios of corrected read counts.

### Purity

- <a name="estimate">[ESTIMATE](http://bioinformatics.mdanderson.org/main/ESTIMATE:Overview)</a> (Estimation of STromal and Immune cells in MAlignant Tumor tissues using Expression data) is a tool for predicting tumor purity, and the presence of infiltrating stromal/immune cells in tumor tissues using gene expression data. ESTIMATE algorithm is based on single sample Gene Set Enrichment Analysis and generates three scores: stromal score (that captures the presence of stroma in tumor tissue), immune score (that represents the infiltration of immune cells in tumor tissue), and estimate score (that infers tumor purity). http://bioinformatics.mdanderson.org/main/ESTIMATE:Overview. R package http://bioinformatics.mdanderson.org/estimate/rpackage.html. Tumor-stroma purity detection, 141 immune and stromal genes, single-sample GSEA analysis. ESTIMATE score as a combination of immune and stromal scores. [Supplementary data](https://www.nature.com/articles/ncomms3612#supplementary-information): `data/ESTIMATE_signatures.xlsx` - A gene list of stromal and immune signatures ([Source](https://media.nature.com/original/nature-assets/ncomms/2013/131011/ncomms3612/extref/ncomms3612-s2.xlsx)); `data/ESTIMATE_scores.xlsx` - A list of stromal, immune, and ESTIMATE scores in TCGA data sets, all cancers, all gene expression platforms ([Source](https://media.nature.com/original/nature-assets/ncomms/2013/131011/ncomms3612/extref/ncomms3612-s3.xlsx)). <details>
    <summary>Paper</summary>
    Yoshihara, Kosuke, Maria Shahmoradgoli, Emmanuel Martínez, Rahulsimham Vegesna, Hoon Kim, Wandaliz Torres-Garcia, Victor Treviño, et al. “Inferring Tumour Purity and Stromal and Immune Cell Admixture from Expression Data.” Nature Communications 4 (2013): 2612. https://doi.org/10.1038/ncomms3612.
</details>

- <a name="isopurer">[ISOpureR](https://CRAN.R-project.org/package=ISOpureR)</a> - Deconvolution of Tumour Profiles to purify tumor samples. Regression-based, uses purified tumor profile to estimate the proportion of tumor samples. Discussion of overfitting due to overparametrization. <details>
    <summary>Paper</summary>
    Quon, Gerald, Syed Haider, Amit G Deshwar, Ang Cui, Paul C Boutros, and Quaid Morris. “Computational Purification of Individual Tumor Gene Expression Profiles Leads to Significant Improvements in Prognostic Prediction.” Genome Medicine 5, no. 3 (2013): 29. https://doi.org/10.1186/gm433.
</details>

- <a name="absolute">`ABSOLUTE`</a> - infers tumor purity, ploidy from SNPs, CNVs. Also detects subclonal heterogeneity. TCGA tumor purity estimation using four methods: [ESTIMATE](#estimate), ABSOLUTE, LUMP, IHC, and a median consensus purity estimation (Aran 2015). Gene expression correlates with purity and may affect correlation and differential expression detection analyses - big confounding effect. [data/ABSOLUTE_scores.xlsx](data/ABSOLUTE_scores.xlsx) - Supplementary Data 1: Tumor purity estimates according to four methods and the consensus method for all TCGA samples with available data. [Source](https://media.nature.com/original/nature-assets/ncomms/2015/151204/ncomms9971/extref/ncomms9971-s2.xlsx). <details>
    <summary>Paper</summary>
    Carter, Scott L., Kristian Cibulskis, Elena Helman, Aaron McKenna, Hui Shen, Travis Zack, Peter W. Laird, et al. “Absolute Quantification of Somatic DNA Alterations in Human Cancer.” Nature Biotechnology 30, no. 5 (May 2012): 413–21. https://doi.org/10.1038/nbt.2203.

    Aran, Dvir, Marina Sirota, and Atul J. Butte. “Systematic Pan-Cancer Analysis of Tumour Purity.” Nature Communications 6, no. 1 (2015): 8971. https://doi.org/10.1038/ncomms9971.
</details>

### Ploidy, CNVs

- <a name="purple">[PURPLE](https://github.com/oicr-gsi/purple)</a> - integrates some tools from hmftools (https://github.com/hartwigmedical/hmftools), including AMBER, COBALT, GRIPSS, PURPLE and LINX. It combines B-allele frequency (BAF) from AMBER, read depth ratios from COBALT, somatic variants and structural variants to estimate the purity and copy number profile of a tumor sample. <details>
    <summary>Paper</summary>
    Shale, Charles, Daniel L. Cameron, Jonathan Baber, et al. “Unscrambling Cancer Genomes via Integrated Analysis of Structural Variation and Copy Number.” Cell Genomics 2, no. 4 (2022): 100112. https://doi.org/10.1016/j.xgen.2022.100112.
</details>

- <a name="ascat">[ASCAT](https://github.com/VanLoo-lab/ascat)</a> - R package to infer tumour purity, ploidy and allele-specific copy number profiles. Arrays or WGS. <details>
    <summary>Paper</summary>
    Ross, Edith M., Kerstin Haase, Peter Van Loo, and Florian Markowetz. “Allele-Specific Multi-Sample Copy Number Segmentation in ASCAT.” Bioinformatics 37, no. 13 (2021): 1909–11. https://doi.org/10.1093/bioinformatics/btaa538.

    Van Loo, Peter, Silje H. Nordgard, Ole Christian Lingjærde, et al. “Allele-Specific Copy Number Analysis of Tumors.” Proceedings of the National Academy of Sciences 107, no. 39 (2010): 16910–15. https://doi.org/10.1073/pnas.1009843107.
</details>

- <a name="hatchet">[HATCHet](https://github.com/raphael-group/hatchet)</a> (Holistic Allele-specific Tumor Copy-number Heterogeneity) - a Python tool that infers allele- and clone-specific CNAs and WGDs jointly across multiple tumor samples from the same patient, leveraging the relationships between clones in these samples. Outperforms six methods (Battenberg, TITAN, THetA, cloneHD, Canopy, and [ReMixT](#remixt)) on multi-sample DNA sequencing data. [MASCoTE](https://github.com/raphael-group/mascote) (Multiple Allele-specific Simulation of Copy-number Tumor Evolution) tool for data simulation. Input: Read-depth ratio (RDR) and B-allele frequency (BAF) for short genomic bins across samples from the same patient. Output: copy number states and clone proportions. [Code](https://github.com/raphael-group/hatchet-paper) to reproduce the paper. <details>
    <summary>Paper</summary>
    Zaccaria, Simone, and Benjamin J. Raphael. “Accurate Quantification of Copy-Number Aberrations and Whole-Genome Duplications in Multi-Sample Tumor Sequencing Data.” Nature Communications 11, no. 1 (December 2020): 4301. https://doi.org/10.1038/s41467-020-17967-y.
</details>

- <a name="genomescope">[GenomeScope](https://github.com/tbenavi1/genomescope2.0)</a> and [Smudgeplot](https://github.com/KamilSJaron/smudgeplot) for ploidy detection directly from sequencing data. Based on k-mer counting using [KMC](https://github.com/refresh-bio/KMC) or [Jellyfish](https://github.com/gmarcais/Jellyfish), negative binomial-based mathematical model. [Web-GenomeScope](http://qb.cshl.edu/genomescope/genomescope2.0/). <details>
    <summary>Paper</summary>
    Ranallo-Benavidez, T. Rhyker, Kamil S. Jaron, and Michael C. Schatz. “GenomeScope 2.0 and Smudgeplot for Reference-Free Profiling of Polyploid Genomes.” Nature Communications 11, no. 1 (2020): 1432. https://doi.org/10.1038/s41467-020-14998-3.
</details>

- <a name="ampliconarchitect">[AmpliconArchitect](https://github.com/virajbdeshpande/AmpliconArchitect)</a> - reconstructs and classifies amplicons as circular or linear from WGS (short-read, paired-end). Validated on simulated and experimental datasets, over a range of coverage (10X most optimal). A model in which focal amplifications arise due to the formation and replication of extrachromosomal DNA. Additional tools: [AmpliconReconstructor](https://github.com/jluebeck/AmpliconReconstructor), [CycleViz](https://github.com/jluebeck/CycleViz). <details>
    <summary>Paper</summary>
    Deshpande, Viraj, Jens Luebeck, Nam-Phuong D. Nguyen, Mehrdad Bakhtiari, Kristen M. Turner, Richard Schwab, Hannah Carter, Paul S. Mischel, and Vineet Bafna. “Exploring the Landscape of Focal Amplifications in Cancer Using AmpliconArchitect.” Nature Communications 10, no. 1 (December 2019): 392. https://doi.org/10.1038/s41467-018-08200-y.

    Wu, Sihan, Kristen M. Turner, Nam Nguyen, et al. “Circular ecDNA Promotes Accessible Chromatin and High Oncogene Expression.” Nature 575, no. 7784 (2019): 699–703. https://doi.org/10.1038/s41586-019-1763-5.
</details>

- <a name="remixt">[ReMixT](https://github.com/amcpherson/remixt)</a> - Clone-specific genomic structure estimation in cancer. Tumor/normal BAM files. <details>
    <summary>Paper</summary>
    McPherson, Andrew W., Andrew Roth, Gavin Ha, et al. “ReMixT: Clone-Specific Genomic Structure Estimation in Cancer.” Genome Biology 18, no. 1 (2017): 140. https://doi.org/10.1186/s13059-017-1267-2.
</details>

- <a name="sequenza">[Sequenza](https://sequenzatools.bitbucket.io/#/home)</a> - paired tumor-normal WGS and WES analysis. Estimates tumor cellularity, ploidy, infers allele-specific copy number profiles. Python-based sequenza-utils perform data preprocessing. R package [sequenza](https://CRAN.R-project.org/package=sequenza) performs the analysis. [Documentation](https://cran.r-project.org/web/packages/sequenza/vignettes/sequenza.html). <details>
    <summary>Paper</summary>
    Favero, F., T. Joshi, A. M. Marquard, N. J. Birkbak, M. Krzystanek, Q. Li, Z. Szallasi, and A. C. Eklund. “Sequenza: Allele-Specific Copy Number and Mutation Profiles from Tumor Sequencing Data.” Annals of Oncology 26, no. 1 (January 2015): 64–70. https://doi.org/10.1093/annonc/mdu479.
</details>

### Deconvolution

See also [RNA-seq_notes/Deconvolution](https://github.com/mdozmorov/RNA-seq_notes#deconvolution)

- <a name="tisch">[Tumor Immune Single-cell Hub (TISCH)](http://tisch.comp-genomics.org/home/)</a> is a scRNA-seq database focusing on tumor microenvironment (TME). TISCH provides detailed cell-type annotation at the single-cell level, enabling the exploration of TME across different cancer types. [Tweet](https://twitter.com/XShirleyLiu/status/1408472207152533506?s=20) <details>
    <summary>Paper</summary>
    Han, Ya, Yuting Wang, Xin Dong, et al. “TISCH2: Expanded Datasets and New Tools for Single-Cell Transcriptome Analyses of the Tumor Microenvironment.” Nucleic Acids Research 51, no. D1 (2023): D1425–31. https://doi.org/10.1093/nar/gkac959.

    Sun, Dongqing, Jin Wang, Ya Han, et al. “TISCH: A Comprehensive Web Resource Enabling Interactive Single-Cell Transcriptome Visualization of Tumor Microenvironment.” Nucleic Acids Research 49, no. D1 (2021): D1420–30. https://doi.org/10.1093/nar/gkaa1020.
</details>

- <a name="tms">[TmS](https://github.com/wwylab/TmS)</a> - tumor-specific total mRNA expression measure, from bulk RNA-seq data. Captures the ratio of total mRNA expression per haploid genome in tumor cells vs. surrounding non-tumor cells (formula, parameters need to be estimated). Takes into account transcript proportion, purity and ploidy, which are estimated through transcriptomic/genomic deconvolution. High TmS is associated with increased risk of disease progression and death. But high TmS is associated with improved disease-free survival (DFS) in patients with early-stage triple-negative breast carcinoma (TNBC) treated with chemotherapy. Evaluated on TCGA, ICGC-EOPC, [METABRIC](#metabric) and TRACERx datasets. Based on [DeMixT](https://github.com/wwylab/DeMixT) R package. <details>
    <summary>Paper</summary>
    Cao, Shaolong, Jennifer R. Wang, Shuangxi Ji, Peng Yang, Yaoyi Dai, Shuai Guo, Matthew D. Montierth, et al. “Estimation of Tumor Cell Total MRNA Expression in 15 Cancer Types Predicts Disease Progression.” Nature Biotechnology 40, no. 11 (November 2022): 1624–33. https://doi.org/10.1038/s41587-022-01342-x.
</details>

- <a name="iobr">[IOBR](https://github.com/IOBR/IOBR)</a> - R package for multi-omics Immuno-Oncology Biological Research, to decode tumor microenvironment and signatures. Four modules: scRNA-seq cell signature and tumor microenvironment deconvolution module (enrichment in scRNA-seq signatures, KEGG, MSigDB, eight deconvolution methods ([CIBERSORT](#cibersort), [ESTIMATE](#estimate), [quanTIseq](#quantiseq), [TIMER](#timer), IPS, MCPCounter, xCell, EPIC)), phenotype module (immunophenotype, tumor metabolism, hypoxia, EMT), mutation module (mutation signatures, MAF format or mutation matrices), model construction module (biomarker, feature selection). Input: count or TPM matrix. [Shiny app](https://yi-xiong.shinyapps.io/IOBRshiny/). <details>
    <summary>Paper</summary>
    Zeng, Dongqiang, Zilan Ye, Rongfang Shen, Guangchuang Yu, Jiani Wu, Yi Xiong, Rui Zhou, et al. “IOBR: Multi-Omics Immuno-Oncology Biological Research to Decode Tumor Microenvironment and Signatures.” Frontiers in Immunology 12 (July 2, 2021): 687975. https://doi.org/10.3389/fimmu.2021.687975.
</details>

- <a name="trust4">[TRUST4](https://github.com/liulab-dfci/TRUST4)</a> - infers tumor-infiltrating TCR and BCR repertoires from bulk and scRNA-seq (5' 10X Genomics kit). https://github.com/liulab-dfci/TRUST4 <details>
    <summary>Paper</summary>
    Song, Li, David Cohen, Zhangyi Ouyang, Yang Cao, Xihao Hu, and X. Shirley Liu. “TRUST4: Immune Repertoire Reconstruction from Bulk and Single-Cell RNA-Seq Data.” Nature Methods 18, no. 6 (2021): 627–30. https://doi.org/10.1038/s41592-021-01142-2.
</details>

- <a name="quantiseq">[quanTIseq](https://icbi.i-med.ac.at/software/quantiseq/doc/)</a> - quantification of the Tumor Immune cell proportions from human RNA-seq data. Input - FASTQ files (Trimmomatic, Kallisto to TPM, normalization), or TPM matrix. Deconvolution into 10 cell types (B, macrophages M1 and M2, Monocytes, Neutrophils, NK, CD8 T, CD4 T, Dendritic cells), and uncharacterized fraction (TIL10 signature). Custom processing of 51 datasets to generate TIL10. Compared with [CIBERSORT](#cibersort), [TIMER](#timer), EPIC on simulated and real-life data. Command line, Docker/Singularity implementation, no GitHub. <details>
    <summary>Paper</summary>
    Finotello, Francesca, Clemens Mayer, Christina Plattner, Gerhard Laschober, Dietmar Rieder, Hubert Hackl, Anne Krogsdam, et al. “Molecular and Pharmacological Modulators of the Tumor Immune Contexture Revealed by Deconvolution of RNA-Seq Data.” Genome Medicine 11, no. 1 (2019): 34. https://doi.org/10.1186/s13073-019-0638-6.
</details>

- <a name="demixt">[DeMixT](https://github.com/wwylab/DeMixTallmaterials)</a> - tumor-stroma-immune transcriptome deconvolution using a three-component model. Requires reference profiles from the stromal component. [Methods](https://www.cell.com/iscience/fulltext/S2589-0042(18)30187-1#secsectitle0070), the iterated conditional modes (ICM) algorithm and a gene-set-based component merging (GSCM) approach for parameter estimation, adaptive integration. Estimates proportions and reconstructs patient-specific gene expression matrices. More accurate than [ISOpure](#isopurer), similar to [CIBERSORT](#cibersort). R package, parallelization with OpenMP. <details>
    <summary>Paper</summary>
    Wang, Zeya, Shaolong Cao, Jeffrey S. Morris, Jaeil Ahn, Rongjie Liu, Svitlana Tyekucheva, Fan Gao, et al. “Transcriptome Deconvolution of Heterogeneous Tumor Samples with Immune Infiltration.” iScience 9 (November 2018): 451–60. https://doi.org/10.1016/j.isci.2018.10.028.

    Cao, Shaolong, Zeya Wang, Fan Gao, Jingxiao Chen, Feng Zhang, Daniel E Frigo, Eleni Efstathiou, Scott Kopetz, and Wenyi Wang. “An R Implementation of Tumor-Stroma-Immune Transcriptome Deconvolution Pipeline Using DeMixT.” Preprint, bioRxiv, March 5, 2019. https://doi.org/10.1101/566075.
</details>

- <a name="tide">[TIDE](http://tide.dfci.harvard.edu/)</a> - Tumor Immune Dysfunction and Exclusion, a gene expression biomarker to predict the clinical response to immune checkpoint blockade using patient-specific gene expression. http://tide.dfci.harvard.edu/ <details>
    <summary>Paper</summary>
    Jiang, Peng, Shengqing Gu, Deng Pan, et al. “Signatures of T Cell Dysfunction and Exclusion Predict Cancer Immunotherapy Response.” Nature Medicine 24, no. 10 (2018): 1550–58. https://doi.org/10.1038/s41591-018-0136-1.
</details>

- <a name="immunophenogram">[Immunophenogram](https://github.com/mui-icbi/Immunophenogram)</a> - partitioning immune cell types in cancer. https://github.com/mui-icbi/Immunophenogram, https://tcia.at/home - immune cells in cancers, estimated using functional GSEA enrichment and [CIBERSORT](#cibersort). Immunophenogram generation: https://github.com/MayerC-imed/Immunophenogram. <details>
    <summary>Paper</summary>
    Charoentong, Pornpimol, Francesca Finotello, Mihaela Angelova, et al. “Pan-Cancer Immunogenomic Analyses Reveal Genotype-Immunophenotype Relationships and Predictors of Response to Checkpoint Blockade.” Cell Reports 18, no. 1 (2017): 248–62. https://doi.org/10.1016/j.celrep.2016.12.019.
</details>

- <a name="timer">[TIMER](https://cistrome.shinyapps.io/timer/)</a> - a resource to estimate the abundance of immune infiltration of six cell types, the effect on survival. Accounting for tumor purity using CHAT R package. Linear regression to estimate immune cell abundance. Macrophage infiltration predicts worse outcome, including BRCA. Signature genes from microarray, merged with RNA-seq using ComBat for batch removal, filtered. All TCGA processed. All data at http://cistrome.org/TIMER/download.html, tool at https://cistrome.shinyapps.io/timer/. <details>
    <summary>Paper</summary>
    Li, Bo, Eric Severson, Jean-Christophe Pignon, Haoquan Zhao, Taiwen Li, Jesse Novak, Peng Jiang, et al. “Comprehensive Analyses of Tumor Immunity: Implications for Cancer Immunotherapy.” Genome Biology 17, no. 1 (2016): 174. https://doi.org/10.1186/s13059-016-1028-7.
</details>

- <a name="immquant">[ImmQuant](http://csgi.tau.ac.il/ImmQuant/downloads.html)</a> - Deconvolution of immune cell lineages. http://csgi.tau.ac.il/ImmQuant/downloads.html. <details>
    <summary>Paper</summary>
    Frishberg, Amit, Avital Brodt, Yael Steuerman, and Irit Gat-Viks. “ImmQuant: A User-Friendly Tool for Inferring Immune Cell-Type Composition from Gene-Expression Data.” Bioinformatics 32, no. 24 (December 15, 2016): 3842–43. https://doi.org/10.1093/bioinformatics/btw535.
</details>

- <a name="cibersort">[CIBERSORT](https://cibersort.stanford.edu/)</a> - cell type identification using Support Vector Regression. p-value for the overall goodness of deconvolution (H0 - no cell types are present in a given gene expression profile), also Pearson and RMSE for estimating goodness of fit. References to six GEP deconvolution methods: linear least-squares regression (LLSR), quadratic programming (QP), perturbation model for gene expression deconvolution (PERT), robust linear regression (RLR), microarray microdissection with analysis of differences (MMAD) and digital sorting algorithm (DSA). References to datasets for benchmarking. <details>
    <summary>Paper</summary>
    Newman, Aaron M., Chih Long Liu, Michael R. Green, Andrew J. Gentles, Weiguo Feng, Yue Xu, Chuong D. Hoang, Maximilian Diehn, and Ash A. Alizadeh. “Robust Enumeration of Cell Subsets from Tissue Expression Profiles.” Nature Methods 12, no. 5 (2015): 453–57. https://doi.org/10.1038/nmeth.3337.
</details>

- <a name="deconrnaseq">[DeconRNASeq](http://bioconductor.org/packages/DeconRNASeq/)</a> - deconvolution of RNA-seq datasets into cell proportions using cell signatures. Non-negative decomposition algorithm (X = AS) solved using quadratic programming. <details>
    <summary>Paper</summary>
    Gong, Ting, and Joseph D. Szustakowski. “DeconRNASeq: A Statistical Framework for Deconvolution of Heterogeneous Tissue Samples Based on mRNA-Seq Data.” Bioinformatics 29, no. 8 (2013): 1083–85. https://doi.org/10.1093/bioinformatics/btt090.
</details>

### BRCA

- TNBC classification based on the hypothesis that the tumor heterogeneity should be reflected in the tissue and cell heterogeneity. 250 pre-treatment samples (127 AA and 123 EA), Louisiana Tumor Registry, tested for ancestry. Using 261 cell type markers from 22 cell types important in breast cancer and tumor microenvironment. Compared with Lehmann's [TNBCtype](#tnbctype), spatial phenotype classifier that provides gene expression signatures of immunophenotypes (excluded, ignored, or inflamed). Survival analysis, ancestry-specific analysis. [Shiny app](https://www.tnbcworkbench.org/TNBCsubtyping/). [Supplementary Table 1: List of all of the cell type-markers.](https://www.biorxiv.org/content/10.1101/2025.07.04.663242v1.supplementary-material). <details>
    <summary>Paper</summary>
    Mesrizadeh, Zahra, Kavitha Mukund, Jovanny Zabaleta, et al. “A Novel Subtyping Method for TNBC with Implications for Prognosis and Therapy.” Preprint, bioRxiv, July 8, 2025. https://doi.org/10.1101/2025.07.04.663242.
</details>

- Three spatial (IHC) immunophenotypes in untreated TNBC (excluded, CD8+ T cells at border, 26%; ignored, minimal CD8+ T cells, 28%; and inflamed, CD8+ T cells at border and center, 46%). Predict response to anti-PD1 treatment, associated with survival (metastasis-free, disease-free, overall). Inflamed had the best prognosis, ignored - the worst. 42 genes most differential among types, [Supplementary Dataset 1](https://www.nature.com/articles/s41467-021-25962-0#Sec27) lists them, including ranking in different types. <details>
    <summary>Paper</summary>
    Hammerl, Dora, John W. M. Martens, Mieke Timmermans, et al. “Spatial Immunophenotypes Predict Response to Anti-PD1 Treatment and Capture Distinct Paths of T Cell Evasion in Triple Negative Breast Cancer.” Nature Communications 12, no. 1 (2021): 5668. https://doi.org/10.1038/s41467-021-25962-0.
</details>

- <a name="hrdetect">[HRDetect](https://github.com/eyzhao/hrdetect-pipeline)</a> (homologous recombination-repair deficiency) classification of TNBC patients. Whole-genome sequencing-based. HRDetect-high have higher chemosensitivity, better survival profiles. <details>
    <summary>Paper</summary>
    Staaf, Johan, Dominik Glodzik, Ana Bosch, Johan Vallon-Christersson, Christel Reuterswärd, Jari Häkkinen, Andrea Degasperi, et al. “Whole-Genome Sequencing of Triple-Negative Breast Cancers in a Population-Based Clinical Study.” Nature Medicine 25, no. 10 (2019): 1526–33. https://doi.org/10.1038/s41591-019-0582-4.
</details>

- <a name="genefu">[genefu](https://www.bioconductor.org/packages/release/bioc/html/genefu.html)</a> R package for PAM50 classification and survival analysis. https://www.bioconductor.org/packages/release/bioc/html/genefu.html <details>
    <summary>Paper</summary>
    Gendoo, Deena M. A., Natchar Ratanasirigulchai, Markus S. Schröder, et al. “Genefu: An R/Bioconductor Package for Computation of Gene Expression-Based Signatures in Breast Cancer.” Bioinformatics 32, no. 7 (2016): 1097–99. https://doi.org/10.1093/bioinformatics/btv693.
</details>

- Gene expression normalization method for improved PAM50 subtyping. Subgroup-specific gene centering algorithm. Subsampling the training cohort (UNC dataset) to match the study dataset by clinicopathological distribution. Defining median from the training subsample, defining its percentile in the study cohort, subtracting that percentile. Improves classification accuracy from 17-33% using global median centering. Figure 2 illustrates the method, [supplementary methods](https://static-content.springer.com/esm/art%3A10.1186%2Fs13058-015-0520-4/MediaObjects/13058_2015_520_MOESM3_ESM.doc) describe the algorithm. Basic R code, [ssBC](https://ccsb.stanford.edu/research/core.html). <details>
    <summary>Paper</summary>
    Zhao, Xi, Einar Andreas Rødland, Robert Tibshirani, and Sylvia Plevritis. “Molecular Subtyping for Clinically Defined Breast Cancer Subgroups.” Breast Cancer Research 17, no. 1 (December 2015): 29. https://doi.org/10.1186/s13058-015-0520-4.
</details>

- <a name="tnbctype">[TNBCtype](http://cbc.mc.vanderbilt.edu/tnbc/index.php)</a> tool to classify triple negative breast cancer samples (microarray gene expression) into six subtypes, http://cbc.mc.vanderbilt.edu/tnbc/index.php <details>
    <summary>Paper</summary>
    Chen, Xi, Jiang Li, William H. Gray, et al. “TNBCtype: A Subtyping Tool for Triple-Negative Breast Cancer.” Cancer Informatics 11 (2012): CIN.S9983. https://doi.org/10.4137/CIN.S9983.
</details>

### OvCa

- <a name="protype">[PrOTYPE](https://ovcare.shinyapps.io/PrOType/)</a> - Ovarian Cancer subtype prediction. Model trained on gene expression from 1650 tumors (specimens from the Ovarian Tumor Tissue Analysis consortium), validated on NanoString data on 3829 tumors. 55 genes, predict with >95% accuracy, also associated with age, stage, residual disease, TILs, outcome. Review of previous studies classifying into 5 outcomes. Random Forest, cross-validation. [Supplemental Table SC7](https://clincancerres.aacrjournals.org/content/early/2020/06/17/1078-0432.CCR-20-0103.figures-only) lists all predictor genes. PrOTYPE web tool to classify NanoString OvCa samples, https://ovcare.shinyapps.io/PrOType/. <details>
    <summary>Paper</summary>
    Talhouk, Aline, Joshy George, Chen Wang, Timothy Budden, Tuan Zea Tan, Derek S Chiu, Stefan Kommoss, et al. “Development and Validation of the Gene-Expression Predictor of High-Grade-Serous Ovarian Carcinoma Molecular SubTYPE (PrOTYPE).” Clinical Cancer Research 26, no. 20 (2020): 5411–23. https://doi.org/10.1158/1078-0432.CCR-20-0103.
</details>

### SCLC

- <a name="sclc-cellminer">[SCLC-CellMiner](https://discover.nci.nih.gov/SclcCellMinerCDB/)</a> - an analysis portal for Small Cell Lung Cancer. Integrating drug sensitivity and methylome (Illumina 80K), CNV (ChAMP, from methylation), and transcriptome data from 118 SCLC cell lines. Integrated data from multiple resources, uniformly processed. Confirms NEUROD1, ASCL1, POU2F3, and YAP1 (NAPY) classification. Table 1 - types of analyses. [Shiny web interface](https://discover.nci.nih.gov/SclcCellMinerCDB/) and [data download](https://zenodo.org/record/3959142#.X9-lf2RKgoI). <details>
    <summary>Paper</summary>
    Tlemsani, Camille, Lorinc Pongor, Fathi Elloumi, Luc Girard, Kenneth E. Huffman, Nitin Roper, Sudhir Varma, et al. “SCLC-CellMiner: A Resource for Small Cell Lung Cancer Cell Line Genomics and Pharmacology Based on Genomic Signatures.” Cell Reports 33, no. 3 (2020): 108296. https://doi.org/10.1016/j.celrep.2020.108296.
</details>

### TCGA

- The most comprehensive review of TCGA-related tools. Table 3 - List of Web servers and databases. <details>
    <summary>Paper</summary>
    Zhang, Zhuo, Hao Li, Shuai Jiang, Ruijiang Li, Wanying Li, Hebing Chen, and Xiaochen Bo. “A Survey and Evaluation of Web-Based Tools/Databases for Variant Analysis of TCGA Data.” Briefings in Bioinformatics 20, no. 4 (2019): 1524–41. https://doi.org/10.1093/bib/bby023.
</details>

- [Normalized TCGA RNA-seq data](https://www.synapse.org/#!Synapse:syn18685536/files/). <details>
    <summary>Paper</summary>
    Yu, Kun, Bin Chen, Dvir Aran, et al. “Comprehensive Transcriptomic Analysis of Cell Lines as Models of Primary Tumors across 22 Tumor Types.” Nature Communications 10, no. 1 (2019): 3574. https://doi.org/10.1038/s41467-019-11415-2.
</details>

- NCI Genomics Data Commons API. https://docs.gdc.cancer.gov/API/Users_Guide/Getting_Started/ - docs. https://github.com/Bioconductor/GenomicDataCommons - R package. [BAM Slicing API](https://docs.gdc.cancer.gov/API/Users_Guide/BAM_Slicing/). <details>
    <summary>Paper</summary>
    Wilson, Shane, Michael Fitzsimons, Martin Ferguson, et al. “Developing Cancer Informatics Applications and Tools Using the NCI Genomic Data Commons API.” Cancer Research 77, no. 21 (2017): e15–18. https://doi.org/10.1158/0008-5472.CAN-17-0598.
</details>

- [Google Cloud Pilot RNA-Sequencing for CCLE and TCGA](https://osf.io/gqrz9/) <details>
    <summary>Paper</summary>
    Tatlow, PJ, and Stephen R. Piccolo. “A Cloud-Based Workflow to Quantify Transcript-Expression Levels in Public Cancer Compendia.” Scientific Reports 6, no. 1 (2016): 39259. https://doi.org/10.1038/srep39259.
</details>

### Integrative

- Review of tools and methods for the integrative analysis of multiple omics data, cancer-oriented. [Table 1](https://journals.sagepub.com/na101/home/literatum/publisher/sage/journals/content/bbia/2020/bbia_14/1177932219899051/20200130/images/large/10.1177_1177932219899051-table1.jpeg) - multi-omics data repositories (TCGA, CPTAC, ICGC, [CCLE](#ccle), [METABRIC](#metabric), TARGET, Omics Discovery Index). Three broad areas of multi-omics analysis: 1. Disease subtyping and classification based on multi-omics profiles; 2. Prediction of biomarkers for various applications including diagnostics and driver genes for diseases; 3. Deriving insights into disease biology. [Table 2](https://journals.sagepub.com/na101/home/literatum/publisher/sage/journals/content/bbia/2020/bbia_14/1177932219899051/20200130/images/large/10.1177_1177932219899051-table2.jpeg) - software categorized by use case (PARADIGM, iClusterPlus, PSDF, BCC, MDI, SNF, PFA, PINSPlus, NEMO, mixOmics, moCluster, MCIA, JIVE, MFA, sMBPLS, T-SVD, Joint NMF). Brief description of each tool, links, exemplary publications. [Table 3](https://journals.sagepub.com/na101/home/literatum/publisher/sage/journals/content/bbia/2020/bbia_14/1177932219899051/20200130/images/large/10.1177_1177932219899051-table3.jpeg) - visualization portals ([cBioPortal](#cbioportal), Firebrowse, [UCSC Xena](#xena), [LinkedOmics](#linkedomics), 3Omics, NetGestalt, OASIS, Paintomics, MethHC). Description of each, data types, analysis examples. <details>
    <summary>Paper</summary>
    Subramanian, Indhupriya, Srikant Verma, Shiva Kumar, Abhay Jere, and Krishanpal Anamika. “Multi-Omics Data Integration, Interpretation, and Its Application.” Bioinformatics and Biology Insights 14 (2020): 1177932219899051. https://doi.org/10.1177/1177932219899051.
</details>

- <a name="celligner">[Celligner](https://github.com/broadinstitute/celligner)</a> - Unsupervised alignment of tumor and cell line gene expression datasets. Contrastive PCA, batch effect correction with mutual nearest neighbors (MNN) method. Outperforms the method of Yi et al (ComBat based), CancerCellNet. Applied to [CCLE](#ccle), TCGA, TARGET, [Treehouse](#treehouse). [Manuscript scripts](https://github.com/broadinstitute/Celligner_ms). <details>
    <summary>Paper</summary>
    Warren, Allison, Yejia Chen, Andrew Jones, et al. “Global Computational Alignment of Tumor and Cell Line Transcriptional Profiles.” Nature Communications 12, no. 1 (2021): 22. https://doi.org/10.1038/s41467-020-20294-x.
</details>

- <a name="ctgs">[CTGS](http://ctgs.biohackers.net/)</a> - web portal for Cancer Target Gene Screening. Visualization, survival. Gene expression, methylation, CNAs, SNPs, clinical info. [METABRIC](#metabric), TCGA, other published data. Similar services: [cBioPortal](#cbioportal), Breast Cancer Integrated Platform (BCIP), MOBCdb, Oncomine, Kaplan–Meier (KM) plotter and TCGA4U. <details>
    <summary>Paper</summary>
    Kim, Hyung-Yong, Hee-Joo Choi, Jeong-Yeon Lee, and Gu Kong. “Cancer Target Gene Screening: A Web Application for Breast Cancer Target Gene Screening Using Multi-Omics Data Analysis.” Briefings in Bioinformatics 21, no. 2 (March 23, 2020): 663–75. https://doi.org/10.1093/bib/bbz003.
</details>

- <a name="linkedomics">[LinkedOmics](http://www.linkedomics.org/login.php)</a> - clinical, genomic (expression, SNPs, CNVs, methylation, miRNAs) and protein expression data from TCGA, CPTAC. Three analysis modules: LinkFinder finds associations between molecular and clinical attributes; LinkCompare compares the associations. LinkInterpreter maps associations to pathways and networks. <details>
    <summary>Paper</summary>
    Vasaikar, Suhas V, Peter Straub, Jing Wang, and Bing Zhang. “LinkedOmics: Analyzing Multi-Omics Data within and across 32 Cancer Types.” Nucleic Acids Research 46, no. D1 (2018): D956–63. https://doi.org/10.1093/nar/gkx1090.
</details>

- <a name="cancersubtypes">[CancerSubtypes](http://bioconductor.org/packages/release/bioc/html/CancerSubtypes.html)</a> - an R package implementing four methods for clustering/subtype identification. Includes consensus nonnegative matrix factorization (CNMF), iCluster, SNF and its variations. Better distinguish survival groups, single file format. <details>
    <summary>Paper</summary>
    Xu, Taosheng, Thuc Duy Le, Lin Liu, Ning Su, Rujing Wang, Bingyu Sun, Antonio Colaprico, Gianluca Bontempi, and Jiuyong Li. “CancerSubtypes: An R/Bioconductor Package for Molecular Cancer Subtype Identification, Validation and Visualization.” Bioinformatics 33, no. 19 (2017): 3131–33. https://doi.org/10.1093/bioinformatics/btx378.
</details>

## Deep Learning

- Review of drug response prediction methods in cancer. Overview of deep learning architectures, Table 1 - DL terminology, Table 2 - data resources (NCI-60, [CCLE](#ccle), GDSC1 etc.), Table 3 - drug combination screening studies. DREAM challenges addressing drug sensitivity. Approaches for building and evaluating drug response prediction models, single-drug (Table 4 - studies, models) and drug combination (Table 6) approaches. [DeepSynergy](#deepsynergy), NCI-ALMANAC dataset, AstraZeneca-Sanger Drug Combination DREAM challenge paper. Evaluation of model ensembles. Deep learning for drug repurposing. Methods for model evaluation, improving performance, increasing interpretability. Deep reading with lots of references. <details>
    <summary>Paper</summary>
    Baptista, Delora, Pedro G Ferreira, and Miguel Rocha. “Deep Learning for Drug Response Prediction in Cancer.” Briefings in Bioinformatics 22, no. 1 (2021): 360–79. https://doi.org/10.1093/bib/bbz171.
</details>

- <a name="screendl">[ScreenDL](https://github.com/csederman/screendl)</a> - drug response prediction model (neural network, fully connected layers) using tumor omics (uncurated mutations, gene expression) and functional screening data (on patients' organoids) to predict the most efficacious treatment (ScreenAhead module, drug selection using principal feature analysis, PFA). Targetable mutations are insufficient to predict response. ScreenDL_PT - PreTrained on drugs' chemical structures (Morgan fingerprints), Hallmark gene signatures from MSigDb, pharmaco-omics screen data (cell line Genomics of Drug Sensitivity in Cancer ([GDSC](#cancerrxgene)) data and matched transcriptomics profiles from Cell Model Passports). Targets - drug response (Z-score transformed natural log of IC50). Outperforms DeepCDR, DualGCN, HiDRA, any single-gene predictor. Performance is worse in cell lines, better in organoids. [Singularity image](https://github.com/JDACS4C-IMPROVE/Singularity). <details>
    <summary>Paper</summary>
    Sederman, Casey, Chieh-Hsiang Yang, Emilio Cortes-Sanchez, et al. “A Precision Oncology-Focused Deep Learning Framework for Personalized Selection of Cancer Therapy.” Preprint, bioRxiv, December 16, 2024. https://doi.org/10.1101/2024.12.12.628190.
</details>

- <a name="tdc">[TDC](https://tdcommons.ai/)</a> (Therapeutics Data Commons) - Kaggle for therapeutics, a resource to access and evaluate AI methods across therapeutic modalities and stages of discovery and development of safe and effective medicines. A framework to evaluate machine learning, contains 66 datasets, 22 learning tasks (single-instance, multi-instance, generative learning), wide variety of tasks (drug response, synergy, gene therapies, etc.). Contains various ML data-processing and algorithmic functions, for model evaluation, dataset splits, data processing, has leaderboards. [PyTDC](https://github.com/mims-harvard/TDC) - Python interface, [HuggingFace](https://huggingface.co/tdc) models. The papers describe details of each dataset, task, and resource. <details>
    <summary>Paper</summary>
    Huang, Kexin, Tianfan Fu, Wenhao Gao, et al. “Therapeutics Data Commons: Machine Learning Datasets and Tasks for Drug Discovery and Development.” Proceedings of the Neural Information Processing Systems Track on Datasets and Benchmarks 1 (2021). https://datasets-benchmarks-proceedings.neurips.cc/paper_files/paper/2021/hash/4c56ff4ce4aaf9573aa5dff913df997a-Abstract-round1.html.

    Huang, Kexin, Tianfan Fu, Wenhao Gao, et al. “Artificial Intelligence Foundation for Therapeutic Science.” Nature Chemical Biology 18, no. 10 (2022): 1033–36. https://doi.org/10.1038/s41589-022-01131-2.
</details>

- <a name="drugcell">[DrugCell](https://github.com/idekerlab/DrugCell)</a> - interpretable neural network, directly mapping neurons of a deep neural network to the Gene Ontology hierarchy. Input - genotype (binary gene indicator) and drugs, output - response of the cell to the drug. Performance is the same as that of an unconstrained network. Trained on 1235 tumor cell lines and 684 drugs. Allows for the detection of synergistic combinations. [Perspective](https://www.sciencedirect.com/science/article/pii/S1535610820305456). <details>
    <summary>Paper</summary>
    Kuenzi, Brent M., Jisoo Park, Samson H. Fong, Kyle S. Sanchez, John Lee, Jason F. Kreisberg, Jianzhu Ma, and Trey Ideker. “Predicting Drug Response and Synergy Using a Deep Learning Model of Human Cancer Cells.” Cancer Cell 38, no. 5 (2020): 672–684.e6. https://doi.org/10.1016/j.ccell.2020.09.014.
</details>

- Drug response prediction from gene expression data. Deep Neural Network (DNN, H2O.ai framework) compared with Elastic Net, Random Forest. Trained on highly variable (by MAD) gene expression in 1001 cell lines and 251 drugs pharmacogenomic dataset ([GDSC](#cancerrxgene), CCLP) to predict IC50. Hyper-parameter optimization using 5-fold cross-validation and minimizing Mean Square Error. Batch correction between the datasets. Tested on unseen patient cohorts (OCCAMS, MD Anderson, TCGA, Multiple Myeloma Consortium) to predict IC50 and test low, medium, high IC50 groups for survival differences. [RDS files data](https://genome.med.nyu.edu/public/tsirigoslab/deep-drug-response/), [R code](https://genome.med.nyu.edu/public/tsirigoslab/deep-drug-response/). <details>
    <summary>Paper</summary>
    Sakellaropoulos, Theodore, Konstantinos Vougas, Sonali Narang, Filippos Koinis, Athanassios Kotsinas, Alexander Polyzos, Tyler J. Moss, et al. “A Deep Learning Framework for Predicting Response to Therapy in Cancer.” Cell Reports 29, no. 11 (2019): 3367–3373.e4. https://doi.org/10.1016/j.celrep.2019.11.017.
</details>

### Image analysis

- <a name="voxtell">[VoxTell](https://github.com/MIC-DKFZ/VoxTell)</a> - text-guided 3D image segmentation (CT, MRI, PET). nnU-Net framework, ResEncL encoder for vision, Qwen3-Embedding-4B encoder for text, cross-modal integration via a two-layer MLP. Repeated image-text integration through the decoding hierarchy. Loss function promoting this integration. Tested on 158 public datasets with over 62K volumetric scans (Appendix B). Outperforms TotalSegmentator, BioMedParse, Text3dSAM, SegVol, SAT on zero-shot segmentation performance and cross-modality and unseen concept generalization, Mask2Former and MaskFormer on ablation study. <details>
    <summary>Paper</summary>
    Rokuss, Maximilian, Moritz Langenberg, Yannick Kirchhoff, et al. “VoxTell: Free-Text Promptable Universal 3D Medical Image Segmentation.” In 2026 IEEE/CVF Conference on Computer Vision and Pattern Recognition (CVPR), 37289–308. IEEE, 2026. https://doi.org/10.1109/CVPR54509.2026.03501.
</details>

- <a name="gigatime">[GigaTIME](https://aka.ms/gigatime_code)</a> - multimodal AI (NestedUNet architecture, encoder-decoder framework) to generate multiplex immunofluorescence images from standard H&E slides. Trained on 40M cells with paired H&E data (VALIS, Virtual Alignment of pathoLogy Image Series) across 21 proteins. Applied to real data (24 cancer types, 306 subtypes), finds associations with staging, survival at the pan-cancer, cancer type, and subtype levels. Independently validated on TCGA. Outperforms CycleGAN. [Dropbox](https://www.dropbox.com/scl/fi/25izrm9spcwifwvjojhuf/GigaTIME_codebase.zip?e=2&file_subpath=%2FGigaTIME&rlkey=1bjydehycmycozwxhjtiv376z&st=1k9sdepl&dl=0) limited download of code. Model at [Microsoft Foundry Labs](https://labs.ai.azure.com/projects/gigatime/) and on [Hugging Face](https://huggingface.co/prov-gigatime/GigaTIME). [Blog post](https://www.microsoft.com/en-us/research/blog/gigatime-scaling-tumor-microenvironment-modeling-using-virtual-population-generated-by-multimodal-ai/). <details>
    <summary>Paper</summary>
    Valanarasu, Jeya Maria Jose, Hanwen Xu, Naoto Usuyama, et al. “Multimodal AI Generates Virtual Population for Tumor Microenvironment Modeling.” Cell 189, no. 2 (2026): 386–400.e19. https://doi.org/10.1016/j.cell.2025.11.016.
</details>

- Breast cancer subtype classification (IDC, ILC, luminal subtypes combined, non-luminal also) using Whole Slide Images (TCGA-BRCA). Two network architectures: ConvNeXt and ResNet. Two patch fusion strategies: early fusion (patch stacking along the channel dimension), intermediate fusion implemented through Multiple Instance Learning. Three aggregation methods (mean pooling, flattening followed by dense layers), attention pooling. Preprocessing: cropping, normalization, background exclusion, 256x256 tiles scored for informativeness, 20X and 40X magnification processed simultaneously. Oversampling, data augmentation (90-degree rotations, horizontal/vertical flips). Early fusion performs well with smaller models. Table 1 - summary of previous studies. <details>
    <summary>Paper</summary>
    Marianini, Cristina, Karl Paygambar, Vincent Meyer, and Mallek Mziou. “Breast Cancer Subtype Prediction from Histopathology: A TCGA-Based Study.” In Proceedings of the 2025 12th International Conference on Biomedical and Bioinformatics Engineering, 41–50. ACM, 2025. https://doi.org/10.1145/3794209.3794216.
</details>

- <a name="sam-med3d">[SAM-Med3D](https://github.com/uni-medical/SAM-Med3D)</a> - Segmentation of volumetric medical images (CT, MRI, Ultrasound), prompt guided. Fully learnable 3D image encoder, 3D prompt encoder, 3D mask decoder. Outperforms SAM-Med2D, SegVol, UNETR, nnU-Net. Trained on SA-Med3D-140K dataset, evaluated on 16 external data. <details>
    <summary>Paper</summary>
    Wang, Haoyu, Sizheng Guo, Jin Ye, et al. “SAM-Med3D: A Vision Foundation Model for General-Purpose Segmentation on Volumetric Medical Images.” IEEE Transactions on Neural Networks and Learning Systems 36, no. 10 (2025): 17599–612. https://doi.org/10.1109/tnnls.2025.3586694.
</details>

- <a name="histai">[Hist.ai](https://hist.ai/#trust)</a> - digital pathology platform. Largest open-access data of whole-slide images (H&E, IHC), some manually annotated. Models for image analysis. [Huggingface](https://huggingface.co/histai/datasets), [GitHub](https://github.com/histai/HISTAI) <details>
    <summary>Paper</summary>
    Nechaev, Dmitry, Alexey Pchelnikov, and Ekaterina Ivanova. “HISTAI: An Open-Source, Large-Scale Whole Slide Image Dataset for Computational Pathology.” Preprint, arXiv, 2025. https://doi.org/10.48550/arXiv.2505.12120.
</details>

- <a name="mousegpt">**MouseGPT**</a> - vision-language model for mouse behavior analysis. Analysis of multi-view video data (42M frames for training), pose estimation, and kinematic embeddings, characterizing mouse pose (Open-vocabulary Behavior Annotation) and analyzing behavior over time (overall, head, limb, torso, keywords), then LLM-guided (LangChain-based) novel behavior analysis and prediction. Prompt examples to characterize each aspect of the mouse's pose, output in JSON. Tested on behavioral patterns of various psychoactive drugs. MouseGPT-Large (>70B parameters) and Lite (7.84B parameters). PyTorch, no product yet. [Import AI summary](https://importai.substack.com/p/import-ai-407-deepmind-sees-agi-by?selection=8091fd55-611b-4180-8f19-fa59134b4292&utm_campaign=post-share-selection&utm_medium=web&triedRedirect=true#:~:text=Automating%20science%20research%20with%20MouseGPT%3A) <details>
    <summary>Paper</summary>
    Xu, Teng, Taotao Zhou, Youjia Wang, et al. “MouseGPT: A Large-Scale Vision-Language Model for Mouse Behavior Analysis.” Preprint, arXiv, March 13, 2025. https://doi.org/10.48550/arXiv.2503.10212.
</details>

- Stain normalization does not improve model performance. Six stain normalization techniques (Reinhard, Macenko, Structure-preserving Color Normalization, Adaptive Color Deconvolution, StainGAN, StainNet), seven ImageNet CNN architectures, pretrained for IDC grading (Four Breast Cancer Grades). Description of template selection methods, each stain normalization technique. References to previous studies with contradictory results about stain normalization. Datasets: the Four Breast Cancer Grades (FBCG) Dataset, https://www.kaggle.com/datasets/ambarish/breakhis, and breast carcinoma histological images from the Department of Pathology, https://zenodo.org/record/834910#.WXhxt4jrPcs. <details>
    <summary>Paper</summary>
    Voon, Wingates, Yan Chai Hum, Yee Kai Tee, et al. “Evaluating the Effectiveness of Stain Normalization Techniques in Automated Grading of Invasive Ductal Carcinoma Histopathological Images.” Scientific Reports 13, no. 1 (2023): 20518. https://doi.org/10.1038/s41598-023-46619-6.
</details>

- Image classification using DL is affected by site-specific differences. Introduction summarizes digital histology research. Methods to eliminate biases - color transfer (Reinhard), color normalization (Macenko), color augmentation. Xception architecture. A quadratic programming solution - equalizing the proportion of patients with/without a feature of interest across each fold. Stain-normalization and color augmentation should be used. [GitHub](https://github.com/fmhoward/PreservedSiteCV). <details>
    <summary>Paper</summary>
    Howard, Frederick M., James Dolezal, Sara Kochanny, et al. “The Impact of Site-Specific Digital Histology Signatures on Deep Learning Model Accuracy and Bias.” Nature Communications 12, no. 1 (2021): 4423. https://doi.org/10.1038/s41467-021-24698-1.
</details>

- Prediction of chromosomal instability (CIN, fraction of genome altered, binarized into high/low) in breast cancer using deep learning on histology images. Tested different convnet architectures, Densenet-121 worked best. TensorFlow2. [Code for CIN](https://github.com/eipm/CIN). <details>
    <summary>Paper</summary>
    Xu, Zhuoran, Akanksha Verma, Uska Naveed, Samuel F. Bakhoum, Pegah Khosravi, and Olivier Elemento. “Deep Learning Predicts Chromosomal Instability from Histopathology Images.” iScience 24, no. 5 (2021): 102394. https://doi.org/10.1016/j.isci.2021.102394.
</details>

- Three CNNs (34-layer ResNet, 16-layer VGG, and Inception v4) for identification of the structural patterns and spatial distribution of Tumor-Infiltrating Lymphocytes from IHC whole slide images of invasive breast cancer samples (SEER, TCGA). Methods, technical details. Outperform previous methods on several performance metrics. Built using PyTorch, with [QuIP](https://sbu-bmi.github.io/quip_distro/) (Quantitative Imaging in Pathology). [GitHub](https://github.com/SBU-BMI/quip_cancer_segmentation). <details>
    <summary>Paper</summary>
    Le, Han, Rajarsi Gupta, Le Hou, Shahira Abousamra, Danielle Fassler, Luke Torre-Healy, Richard A. Moffitt, et al. “Utilizing Automated Breast Cancer Detection to Identify Spatial Distributions of Tumor-Infiltrating Lymphocytes in Invasive Breast Cancer.” The American Journal of Pathology 190, no. 7 (2020): 1491–504. https://doi.org/10.1016/j.ajpath.2020.03.012.
</details>

- <a name="histobreast">[HISTOBREAST](https://osf.io/2c6ed/)</a> - brightfield microscopy images of Haematoxylin - Eosin (H&E) stained breast tissue (moderately differentiated (G2) invasive breast cancer of no special type). Different acquisition conditions, two magnifications (5X, 50X). Neighbour image tiles (16) and ensemble of mosaics composed from different combinations of the available image tiles, exhibiting progressively degraded quality levels. Can serve for benchmarking and developing new image processing techniques. <details>
    <summary>Paper</summary>
    Buga, Roxana M., Tiberiu Totu, Adrian Dumitru, Mariana Costache, Iustin Floroiu, Nataša Sladoje, and Stefan G. Stanciu. “HISTOBREAST, a Collection of Brightfield Microscopy Images of Haematoxylin and Eosin Stained Breast Tissue.” Scientific Data 7, no. 1 (December 2020): 169. https://doi.org/10.1038/s41597-020-0500-0.
</details>

- <a name="deeppath">[DeepPATH](https://github.com/ncoudray/DeepPATH)</a> - Lung cancer image classification using deep convolutional neural network. Classification by tumor type, mutation type. Refs to other image classification studies that use deep learning. GoogleNet inception v3 architecture. Training, validation, testing cohorts (70%, 15%, 15%). Details on image processing. https://github.com/ncoudray/DeepPATH. <details>
    <summary>Paper</summary>
    Coudray, Nicolas, Paolo Santiago Ocampo, Theodore Sakellaropoulos, Navneet Narula, Matija Snuderl, David Fenyö, Andre L. Moreira, Narges Razavian, and Aristotelis Tsirigos. “Classification and Mutation Prediction from Non–Small Cell Lung Cancer Histopathology Images Using Deep Learning.” Nature Medicine 24, no. 10 (October 2018): 1559–67. https://doi.org/10.1038/s41591-018-0177-5.
</details>

- <a name="head-neck-ct-atlas">[Head-Neck-CT-Atlas](http://doi.org/10.7937/K9/TCIA.2017.umz8dv6s)</a> - Data from Head and Neck Cancer CT Atlas, a part of TCIA. 433,384 DICOM files from 3,225 series and 765 studies collected from 215 patients, as well as a single XLSX file including all of the demographic, clinical, treatment, and body-composition data. DICOM format visualized in, e.g., [3D Slicer](https://www.slicer.org/). Processed with [Posda Tools](https://github.com/UAMS-DBMI/PosdaTools), scripts for receiving, parsing, dumping, and modifying DICOM files, import into the DICOM database. <details>
    <summary>Paper</summary>
    Grossberg, Aaron J., Abdallah S. R. Mohamed, Hesham El Halawani, William C. Bennett, Kirk E. Smith, Tracy S. Nolan, Bowman Williams, et al. “Imaging and Clinical Data Archive for Head and Neck Squamous Cell Carcinoma Patients Treated with Radiotherapy.” Scientific Data 5 (September 4, 2018): 180173. https://doi.org/10.1038/sdata.2018.173.
</details>

- Machine learning image analysis, histopathology, review and references. Areas of application. Table 1 - overview of papers dealing with problems and solutions (color, magnification). Table 2 - downloadable datasets. Table 3 - datasets with annotations. <details>
    <summary>Paper</summary>
    Komura, Daisuke, and Shumpei Ishikawa. “Machine Learning Methods for Histopathological Image Analysis.” Computational and Structural Biotechnology Journal 16 (2018): 34–42. https://doi.org/10.1016/j.csbj.2018.01.001.
</details>

- [High content image analysis with CellProfiler (2D and 3D)](https://github.com/hmbotelho/SPAOM2020-ws1-high-content-screening) - detailed Python- and R-based workshop

- <a name="ihcount">[IHCount](https://github.com/mui-icbi/IHCount)</a> - IHC-image analysis workflow, https://github.com/mui-icbi/IHCount

- <a name="pathology-learning">[pathology_learning](https://github.com/millett/pathology_learning)</a> - Using traditional machine learning and deep learning methods to predict stuff from TCGA pathology slides. [https://github.com/millett/pathology_learning](https://github.com/millett/pathology_learning)

### Image normalization methods

- Macenko method for normalizing histology slide colors. Two stain vectors, separate for hematoxylin and eosin - the proportion of each wavelength absorbed. RGB color intensity is -log10 converted to optical density, a product of the stain vectors and the saturation of each of the stains matrices (linear combination of these stain vectors). Transform the image into an optical density (OD) space, estimate the primary stain vectors using Singular Value Decomposition (SVD), separate the image into its stain components, normalize these components to a reference distribution, and then reconstruct the normalized image. [Explanation and Python implementation](https://www.geeksforgeeks.org/machine-learning/macenko-method-for-normalizing-histology-slides-for-quantitative-analysis/). More stain normalization implementations [Stain_Normalization](https://github.com/wanghao14/Stain_Normalization). <details>
    <summary>Paper</summary>
    Macenko, Marc, Marc Niethammer, J. S. Marron, et al. “A Method for Normalizing Histology Slides for Quantitative Analysis.” 2009 IEEE International Symposium on Biomedical Imaging: From Nano to Macro, June 2009, 1107–10. https://doi.org/10.1109/ISBI.2009.5193250.
</details>

## Clonal analysis

- Single-cell lineage-tracing technology, to study the routes and drivers of metastasis. Cas9 cuts a defined genomic locus resulting in a stable indel allele; as cells divide, they accrue more indels at additional sites that will be used to resolve phylogenies of individual cells. Engineered A549 cells (A549-LT) to contain luciferase for live imaging, Cas9 for generating heritable indels, 10 uniquely barcoded copies of the target site to record lineage information, sgRNAs to direct Cas9 to target sites. Embedded in matrigel, implanted in lung of immunodeficient mice. Out of 5000 cells, 2100 clones can be distinguished, only about 100 engrafted. Investigation of metastatic drivers, heterogeneity. Phylogenies reconstructed using [Cassiopeia](https://yoseflab.github.io/software/cassiopeia/). [Supplementary material](https://doi.org/10.1126/science.abc1944) - Tables of metastasis-associated genes identified in the four mouse experiments, including positive and negative metastatic gene signature. <details>
    <summary>Paper</summary>
    Quinn, Jeffrey J., Matthew G. Jones, Ross A. Okimoto, Shigeki Nanjo, Michelle M. Chan, Nir Yosef, Trever G. Bivona, and Jonathan S. Weissman. “Single-Cell Lineages Reveal the Rates, Routes, and Drivers of Metastasis in Cancer Xenografts.” Science 371, no. 6532 (February 26, 2021): eabc1944. https://doi.org/10.1126/science.abc1944.
</details>

- <a name="ape">[ape](https://cran.r-project.org/web/packages/ape/index.html)</a> - R package, Analyses of Phylogenetics and Evolution, https://cran.r-project.org/web/packages/ape/index.html <details>
    <summary>Paper</summary>
    Paradis, Emmanuel, and Klaus Schliep. “ape 5.0: An Environment for Modern Phylogenetics and Evolutionary Analyses in R.” Bioinformatics 35, no. 3 (2019): 526–28. https://doi.org/10.1093/bioinformatics/bty633.
</details>

- <a name="machina">[MACHINA](https://github.com/raphael-group/machina)</a> - Metastatic And Clonal History INtegrative Analysis. https://github.com/raphael-group/machina <details>
    <summary>Paper</summary>
    El-Kebir, Mohammed, Gryte Satas, and Benjamin J. Raphael. “Inferring Parsimonious Migration Histories for Metastatic Cancers.” Nature Genetics 50, no. 5 (2018): 718–26. https://doi.org/10.1038/s41588-018-0106-z.
</details>

- <a name="clonevol">[clonevol](https://github.com/hdng/clonevol)</a> R package, Inferring and visualizing clonal evolution in multi-sample cancer sequencing. https://github.com/hdng/clonevol. <details>
    <summary>Paper</summary>
    Dang, H. X., B. S. White, S. M. Foltz, C. A. Miller, J. Luo, R. C. Fields, and C. A. Maher. “ClonEvol: Clonal Ordering and Visualization in Cancer Sequencing.” Annals of Oncology: Official Journal of the European Society for Medical Oncology 28, no. 12 (December 1, 2017): 3076–82. https://doi.org/10.1093/annonc/mdx517.
</details>

- <a name="e-scape">`E-scape`</a> - cancer evolution visualization. Timescape - time series analysis, visualizing temporal clonal evolution data, http://bioconductor.org/packages/release/bioc/html/timescape.html ([Examples](https://bioconductor.org/packages/release/bioc/vignettes/timescape/inst/doc/timescape_vignette.html), [GitHub](https://github.com/shahcompbio/timescape)), MapScape - spatial distribution, http://bioconductor.org/packages/release/bioc/html/mapscape.html, CellScape - single-cell phylogenetic, http://bioconductor.org/packages/release/bioc/html/cellscape.html. <details>
    <summary>Paper</summary>
    Smith, Maia A., Cydney B. Nielsen, Fong Chun Chan, Andrew McPherson, Andrew Roth, Hossein Farahani, Daniel Machev, Adi Steif, and Sohrab P. Shah. “E-Scape: Interactive Visualization of Single-Cell Phylogenetics and Cancer Evolution.” Nature Methods 14, no. 6 (2017): 549–50. https://doi.org/10.1038/nmeth.4303.
</details>

- <a name="treeomics">[treeomics](https://github.com/johannesreiter/treeomics)</a> - Decrypting somatic mutation patterns to reveal the evolution of cancer. https://github.com/johannesreiter/treeomics <details>
    <summary>Paper</summary>
    Reiter, Johannes G., Alvin P. Makohon-Moore, Jeffrey M. Gerold, et al. “Reconstructing Metastatic Seeding Patterns of Human Cancers.” Nature Communications 8, no. 1 (2017): 14114. https://doi.org/10.1038/ncomms14114.
</details>

- <a name="fishplot">[fishplot](https://github.com/chrisamiller/fishplot)</a> - Create timecourse "fish plots" that show changes in the clonal architecture of tumors. https://github.com/chrisamiller/fishplot <details>
    <summary>Paper</summary>
    Miller, Christopher A., Joshua McMichael, Ha X. Dang, et al. “Visualizing Tumor Evolution with the Fishplot Package for R.” BMC Genomics 17, no. 1 (2016): 880. https://doi.org/10.1186/s12864-016-3195-z.
</details>

- <a name="onconem">[oncoNEM](https://bitbucket.org/edith_ross/onconem)</a> - A package for inferring clonal lineage trees from single-cell somatic single nucleotide variants. https://bitbucket.org/edith_ross/onconem <details>
    <summary>Paper</summary>
    Ross, Edith M., and Florian Markowetz. “OncoNEM: Inferring Tumor Evolution from Single-Cell Sequencing Data.” Genome Biology 17, no. 1 (2016): 69. https://doi.org/10.1186/s13059-016-0929-9.
</details>

- <a name="sciclone">[SciClone](https://github.com/genome/sciclone)</a> - number and genetic composition of tumor subclones by analyzing the variant allele frequencies of somatic mutations. Excludes CNV regions. https://github.com/genome/sciclone <details>
    <summary>Paper</summary>
    Miller, Christopher A., Brian S. White, Nathan D. Dees, et al. “SciClone: Inferring Clonal Architecture and Tracking the Spatial and Temporal Patterns of Tumor Evolution.” PLOS Computational Biology 10, no. 8 (2014): e1003665. https://doi.org/10.1371/journal.pcbi.1003665.
</details>

- <a name="medicc">[MEDICC](https://bitbucket.org/rfs/medicc)</a> - Minimum Event Distance for Intra-tumour Copy number Comparisons. https://bitbucket.org/rfs/medicc <details>
    <summary>Paper</summary>
    Schwarz, Roland F., Anne Trinh, Botond Sipos, James D. Brenton, Nick Goldman, and Florian Markowetz. “Phylogenetic Quantification of Intra-Tumour Heterogeneity.” PLOS Computational Biology 10, no. 4 (2014): e1003535. https://doi.org/10.1371/journal.pcbi.1003535.
</details>

- <a name="pyclone">[PyClone](https://github.com/Roth-Lab/pyclone)</a> - a statistical model (Bayesian clustering method) for inferring the clonal populations from deeply (over 100X) sequenced data in a single patient. <details>
    <summary>Paper</summary>
    Roth, Andrew, Jaswinder Khattra, Damian Yap, Adrian Wan, Emma Laks, Justina Biele, Gavin Ha, Samuel Aparicio, Alexandre Bouchard-Côté, and Sohrab P Shah. “PyClone: Statistical Inference of Clonal Population Structure in Cancer.” Nature Methods 11, no. 4 (2014): 396–98. https://doi.org/10.1038/nmeth.2883.
</details>

- <a name="awesome-cancerevolution">[Awesome-CancerEvolution](https://github.com/iron-lion/Awesome-CancerEvolution)</a> - list of papers and tools for studying cancer evolution. https://github.com/iron-lion/Awesome-CancerEvolution

## Survival analysis

- [Survival analysis in genomics R tutorial/workflow](https://ocbe-uio.github.io/survomics/survomics.html). Cox-type penalized regression (Lasso, adaptive Lasso, Elastic Net, Group-Lasso, Sparse Group-Lasso, SCAD, SIS) and hierarchical Bayesian models for feature selection. Feature stability analysis. TCGA, BRCA, code on [GitHub](https://github.com/ocbe-uio/survomics). <details>
    <summary>Paper</summary>
    Zhao, Zhi, John Zobolas, Manuela Zucknick, and Tero Aittokallio. “Tutorial on Survival Modeling with Applications to Omics Data.” Bioinformatics 40, no. 3 (2024): btae132. https://doi.org/10.1093/bioinformatics/btae132.
</details>

- <a name="csurvival">[cSurvival](https://tau.cmmt.ubc.ca/cSurvival/)</a> - multi-omics survival analysis. Expression, mutation, CNV, miRNA, methylation, protein measures. Optimal cutoff selection by scanning for minimal p-value, grid search for multiple predictors, correction for multiple testing. Differential dependency and cell viability analysis. TCGA, TARGET, [DepMap](#depmap) data. [eVITTA](https://tau.cmmt.ubc.ca/eVITTA/) gene signatures. Three additional features: (i) joint analysis with two genomic predictors to identify interacting biomarkers; (ii) gene set level analysis; and (iii) integration of clinical and experimental cell line studies to generate synergistic biological insights. <details>
    <summary>Paper</summary>
    Cheng, Xuanjin, Yongxing Liu, Jiahe Wang, Yujie Chen, Andrew Gordon Robertson, Xuekui Zhang, Steven J M Jones, and Stefan Taubert. “CSurvival: A Web Resource for Biomarker Interactions in Cancer Outcomes and in Cell Lines.” Briefings in Bioinformatics 23, no. 3 (2022): bbac090. https://doi.org/10.1093/bib/bbac090.
</details>

- <a name="bc-genexminer">[Breast Cancer Gene-Expression Miner v4.4](http://bcgenex.centregauducheau.fr/BC-GEM/GEM-Accueil.php?js=1)</a> - gene expression, correlation, and survival analysis in different microarray (e.g., [METABRIC](#metabric)) and RNA-seq (e.g., TCGA) datasets <details>
    <summary>Paper</summary>
    Jézéquel, Pascal, Wilfried Gouraud, Fadoua Ben Azzouz, et al. “bc-GenExMiner 4.5: New Mining Module Computes Breast Cancer Differential Gene Expression Analyses.” Database 2021 (2021): baab007. https://doi.org/10.1093/database/baab007.
</details>

- <a name="gepia2">[GEPIA2](http://gepia2.cancer-pku.cn)</a> - isoform-level TCGA analysis. Cancer subtype-specific analyses. Eight types of expression analyses, and additional Cancer Subtype Classifier and Expression Comparison. Python package for API access. http://gepia2.cancer-pku.cn. <details>
    <summary>Paper</summary>
    Tang, Zefang, Boxi Kang, Chenwei Li, Tianxiang Chen, and Zemin Zhang. “GEPIA2: An Enhanced Web Server for Large-Scale Expression Profiling and Interactive Analysis.” Nucleic Acids Research 47, no. W1 (2019): W556–60. https://doi.org/10.1093/nar/gkz430.
</details>

- <a name="human-protein-atlas">[The Human Protein Atlas: Pathology atlas](http://www.proteinatlas.org/)</a> - Gene- and protein expression data in multiple cancer tissues, cell lines. Easy one-gene search, summary of tissue-specific expression, survival significance. http://www.proteinatlas.org/. [Data download](http://www.proteinatlas.org/about/download) - tissue-specific gene expression in cancer and normal, isoform expression, protein expression. [Supplementary material](http://science.sciencemag.org/content/suppl/2017/08/16/357.6352.eaan2507.DC1): [Table S2](https://science.sciencemag.org/highwire/filestream/698233/field_highwire_adjunct_files/0/Supplementary-Tables.zip) - summary of tissue-specific expression for each gene, in normal and cancer tissues; [Table S6](https://science.sciencemag.org/highwire/filestream/698233/field_highwire_adjunct_files/0/Supplementary-Tables.zip) - summary of survival prognostic value, with a simple "favorable/unfavorable" label for each gene, each worksheet corresponds to a different cancer; [Table S8](https://science.sciencemag.org/highwire/filestream/698233/field_highwire_adjunct_files/0/Supplementary-Tables.zip) - per-gene summary, in which cancers it is prognostic of survival. <details>
    <summary>Paper</summary>
    Uhlen, Mathias, Cheng Zhang, Sunjae Lee, et al. “A Pathology Atlas of the Human Cancer Transcriptome.” Science 357, no. 6352 (2017): eaan2507. https://doi.org/10.1126/science.aan2507.
</details>

- <a name="ualcan">[UALCAN](http://ualcan.path.uab.edu/)</a> - Gene-centric, tumor-normal expression, survival analysis, TCGA cancers. http://ualcan.path.uab.edu/. <details>
    <summary>Paper</summary>
    Chandrashekar, Darshan S., Bhuwan Bashel, Sai Akshaya Hodigere Balasubramanya, et al. “UALCAN: A Portal for Facilitating Tumor Subgroup Gene Expression and Survival Analyses.” Neoplasia 19, no. 8 (2017): 649–58. https://doi.org/10.1016/j.neo.2017.05.002.
</details>

- <a name="gepia">[GEPIA](http://gepia.cancer-pku.cn/)</a> - single- and multiple-gene analyses of TCGA data. Gene expression in different tumor-normal comparisons, differentially expressed genes, correlation analysis, similar genes, survival analysis. TCGA and GTEx web interface. Classical analyses - differential expression analysis, profiling plotting, correlation analysis, patient survival analysis, similar gene detection and dimensionality reduction analysis. http://gepia.cancer-pku.cn/. <details>
    <summary>Paper</summary>
    Tang, Zefang, Chenwei Li, Boxi Kang, Ge Gao, Cheng Li, and Zemin Zhang. “GEPIA: A Web Server for Cancer and Normal Gene Expression Profiling and Interactive Analyses.” Nucleic Acids Research 45, no. W1 (2017): W98–102. https://doi.org/10.1093/nar/gkx247.
</details>

- <a name="oncolnc">[OncoLnc](http://www.oncolnc.org/)</a> - Gene-centric, survival analysis in any TCGA cancer. http://www.oncolnc.org/ <details>
    <summary>Paper</summary>
    Anaya, Jordan. “OncoLnc: Linking TCGA Survival Data to mRNAs, miRNAs, and lncRNAs.” PeerJ Computer Science 2 (2016): e67. https://doi.org/10.7717/peerj-cs.67.
</details>

- <a name="g-2-o">[G-2-O, Genotype to Outcome](http://www.g-2-o.com/)</a> - web-server linking mutation (or CNV) of a gene to clinical outcome (survival) by utilizing next-generation sequencing and gene chip data. For breast and lung cancer. <details>
    <summary>Paper</summary>
    Pongor, Lőrinc, Máté Kormos, Christos Hatzis, Lajos Pusztai, András Szabó, and Balázs Győrffy. “A Genome-Wide Approach to Link Genotype to Clinical Outcome by Utilizing Next Generation Sequencing and Gene Chip Data of 6,697 Breast Cancer Patients.” Genome Medicine 7, no. 1 (2015): 104. https://doi.org/10.1186/s13073-015-0228-1.
</details>

- <a name="precog">[PRECOG](https://precog.stanford.edu)</a> - PREdiction of Clinical Outcomes from Genomic Profiles. Gene-centric, quick overview of survival effect of a gene across all cancers, KM plots. https://precog.stanford.edu. TCGA pan-cancer survival analysis PRECOG, [CIBERSORT](#cibersort). 39 cancers. Intro into heterogeneity. Z-score description. Batch effect does not significantly affect z-scores. 2/3 prognostic genes shared across cancers. AutoSOME clustering method. <details>
    <summary>Paper</summary>
    Gentles, Andrew J., Aaron M. Newman, Chih Long Liu, Scott V. Bratman, Weiguo Feng, Dongkyoon Kim, Viswam S. Nair, et al. “The Prognostic Landscape of Genes and Infiltrating Immune Cells across Human Cancers.” Nature Medicine 21, no. 8 (August 2015): 938–45. https://doi.org/10.1038/nm.3909.
</details>

- <a name="km-plotter">[KM plotter](http://kmplot.com/)</a> - Gene-centric, customizable survival analysis for breast, ovarian, lung, gastric cancers. http://kmplot.com/. Capable of assessing the effect of 54,675 genes on survival using 18,674 cancer samples. These include 5,143 breast, 1,816 ovarian, 2,437 lung, 364 liver, 1,065 gastric cancer patients with relapse-free and overall survival data. The miRNA subsystems include an additional 11,456 samples from 20 different cancer types. The primary purpose of the tool is meta-analysis-based biomarker assessment. Cutoff selection for survival by scanning gene expression range. <details>
    <summary>Paper</summary>
    Györffy, Balazs, Andras Lanczky, Aron C. Eklund, Carsten Denkert, Jan Budczies, Qiyuan Li, and Zoltan Szallasi. “An Online Survival Analysis Tool to Rapidly Assess the Effect of 22,277 Genes on Breast Cancer Prognosis Using Microarray Data of 1,809 Patients.” Breast Cancer Research and Treatment 123, no. 3 (October 2010): 725–31. https://doi.org/10.1007/s10549-009-0674-9.
</details>

- <a name="tcgaportal">[www.tcgaportal.org](http://tcgaportal.org/index.html)</a> - web server for survival analysis using TCGA data

- <a name="r2">[R2](http://hgserver1.amc.nl/)</a> - Genomics Analysis and Visualization Platform. Gene-centric, survival analysis, collection of preprocessed microarray studies. http://hgserver1.amc.nl/

- <a name="betastasis">[Project Betastasis](http://www.betastasis.com/)</a> - Gene-centric, survival analysis, gene expression, select cancer studies. http://www.betastasis.com/

<!--
- `PrognoScan`, Gene-centric, survival effect of a gene in cancer studies from GEO. http://dna00.bio.kyutech.ac.jp/PrognoScan/
-->

### Methods to find best cutoff for survival

- <a name="cutoff-finder">[Cutoff Finder](http://molpath.charite.de/cutoff/)</a> - web tool for finding optimal dichotomization with respect to an outcome or survival variable. Five methods. http://molpath.charite.de/cutoff/. <details>
    <summary>Paper</summary>
    Budczies, Jan, Frederick Klauschen, Bruno V. Sinn, Balázs Győrffy, Wolfgang D. Schmitt, Silvia Darb-Esfahani, and Carsten Denkert. “Cutoff Finder: A Comprehensive and Straightforward Web Application Enabling Rapid Biomarker Cutoff Optimization.” PLOS ONE 7, no. 12 (2012): e51862. https://doi.org/10.1371/journal.pone.0051862.
</details>

- <a name="ctree">`ctree`</a> function for automatic cutoff finding and building a regression tree out of multiple covariates. `partykit::ctree()`. <details>
    <summary>Paper</summary>
    Hothorn, Torsten, Kurt Hornik, and Achim Zeileis. “Unbiased Recursive Partitioning: A Conditional Inference Framework.” Journal of Computational and Graphical Statistics 15, no. 3 (2006): 651–74. https://doi.org/10.1198/106186006x133933.
</details>

## Cancer driver genes

- Many cancer genes switch between one-hit and two-hit drivers. Mutations of genes in the same biological pathway are a contributing factor. Higher-order interactions are abundant. [GitHub](https://github.com/SolipParkLab/CancerFitness), [Supplementary Information](https://www.nature.com/articles/s41467-021-27242-3#Sec19). [Park_2021_cancer_genes.xlsx](data/Park_2021_cancer_genes.xlsx) - Supplementary Dataset 1, 201 genes include 117 tumor-suppressor genes (TSGs), 77 oncogenes (OGs) and 7 dual-function genes (DFGs) <details>
    <summary>Paper</summary>
    Park, Solip, Fran Supek, and Ben Lehner. “Higher Order Genetic Interactions Switch Cancer Genes from Two-Hit to One-Hit Drivers.” Nature Communications 12, no. 1 (2021): 7051. https://doi.org/10.1038/s41467-021-27242-3.
</details>

- <a name="moma">[MOMA Oncogenic Architecture](http://www.mr-graph.org/)</a> - A network-based integrative genomic analysis of 20 The Cancer Genome Atlas cohorts characterizes conserved master regulator blocks underlying cancer hallmarks across different tumor types, providing insights into the connection between genetic alterations and tumor transcriptional identity. [Tumor Subtypes Explorer](http://www.mr-graph.org/). Integrative genomic analysis of 20 TCGA cohorts identifies 112 distinct tumor subtypes; 407 master regulators (MRs) canalize the effects of mutations to implement cancer states; 24 conserved master regulator blocks regulate cancer hallmarks across tumors. Supplementary material with data: Table S1 - summary, cancer subtypes; Table S2 - master regulators, tumor checkpoints (hyperconnected modules); Table S4 - 24 MR modules (genes in them), their association with survival, enrichment in hallmarks of cancer, upstream genomics; Table S6 - Cluster maps of each cancer cohort into subtypes by master regulators. <details>
    <summary>Paper</summary>
    Paull, Evan O., Alvaro Aytes, Sunny J. Jones, Prem S. Subramaniam, Federico M. Giorgi, Eugene F. Douglass, Somnath Tagore, et al. “A Modular Master Regulator Landscape Controls Cancer Transcriptional Identity.” Cell 184, no. 2 (2021): 334–351.e20. https://doi.org/10.1016/j.cell.2020.11.045.
</details>

- Integrative pathway and network analysis of 2583 cancers (27 tumor types) identified 87 driver Pathway Implicated Driver (PID) genes with coding variants (PID-C) and 93 drivers with noncoding variants (PID-N). These gene classes are associated with different biological processes. Six pathway databases, seven pathway and network methods, data references in Methods. Non-Coding Added Value (NCVA) score to identify genes with noncoding variants increasing the overall significance. [Supplementary Data 2: PID-C genes. List of 87 genes](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-14367-0/MediaObjects/41467_2020_14367_MOESM4_ESM.txt), [PCAWG_2020_PID_C_87_genes.txt](data/PCAWG_2020_PID_C_87_genes.txt); [Supplementary Data 3: PID-N genes. List of 93 genes](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-14367-0/MediaObjects/41467_2020_14367_MOESM5_ESM.txt), [PCAWG_2020_PID_N_93_genes.txt](data/PCAWG_2020_PID_N_93_genes.txt). More lists in [Supplementary data](https://www.nature.com/articles/s41467-020-14367-0#Sec23), [description](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-14367-0/MediaObjects/41467_2020_14367_MOESM2_ESM.pdf). <details>
    <summary>Paper</summary>
    Reyna, Matthew A., David Haan, Marta Paczkowska, et al. “Pathway and Network Analysis of More than 2500 Whole Cancer Genomes.” Nature Communications 11, no. 1 (2020): 729. https://doi.org/10.1038/s41467-020-14367-0.
</details>

- Nucleotide context of mutations is associated with driver/passenger status. Pan-cancer analysis (data from 87 studies, including TCGA), seven methods for driver-gene detection, 460 driver genes clustered into 21 cancer-related pathways. Apoptosis regulation and chromatin modification are recurrent pathways. MutPanning software (Mac, Windows, Java) for analyzing nucleotide context. [Dietlein_2020_Drivers.xlsx](data/Dietlein_2020_Drivers.xlsx) - [Supplementary Tables 1–5](https://www.nature.com/articles/s41588-019-0572-y#Sec32): Supplementary Table 3 - Stratification of gene-tumor pairs based on their literature support (460 genes aggregated by cancer type); Supplementary Table 4 - Stratification of driver genes based on their literature support (460 genes aggregated by gene); Supplementary Table 5 - Literature references for additional cancer genes (30 genes). <details>
    <summary>Paper</summary>
    Dietlein, Felix, Donate Weghorn, Amaro Taylor-Weiner, André Richters, Brendan Reardon, David Liu, Eric S. Lander, Eliezer M. Van Allen, and Shamil R. Sunyaev. “Identification of Cancer Driver Genes Based on Nucleotide Context.” Nature Genetics 52, no. 2 (2020): 208–18. https://doi.org/10.1038/s41588-019-0572-y.
</details>

- <a name="moonlightr">[MoonlightR](https://github.com/ibsquare/MoonlightR)</a> - integrative analysis of TCGA data to predict cancer driver genes. http://bioconductor.org/packages/release/bioc/vignettes/MoonlightR/inst/doc/Moonlight.html, https://github.com/ibsquare/MoonlightR. [Supplementary Data 5](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-019-13803-0/MediaObjects/41467_2019_13803_MOESM8_ESM.xlsx) - Cancer Driver Genes for TCGA BRCA molecular subtypes; [Supplementary Data 6](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-019-13803-0/MediaObjects/41467_2019_13803_MOESM9_ESM.xlsx) - Moonlight’s oncogenic mediators in 18 cancer types; other supplementary data - oncogenic mediators overlapping with methylation, chromatin accessibility, copy number changes, mutations, survival. <details>
    <summary>Paper</summary>
    Colaprico, Antonio, Catharina Olsen, Matthew H. Bailey, Gabriel J. Odom, Thilde Terkelsen, Tiago C. Silva, André V. Olsen, et al. “Interpreting Pathways to Discover Cancer Driver Genes with Moonlight.” Nature Communications 11, no. 1 (December 2020): 69. https://doi.org/10.1038/s41467-019-13803-0.
</details>

- <a name="driverdbv3">[DriverDBv3](http://driverdb.tms.cmu.edu.tw/)</a> - A database for human cancer driver gene research. Search cancers, genes, downloads. <details>
    <summary>Paper</summary>
    Liu, Shu-Hsuan, Pei-Chun Shen, Chen-Yang Chen, et al. “DriverDBv3: A Multi-Omics Database for Cancer Driver Gene Research.” Nucleic Acids Research 48, no. D1 (2020): D863–70. https://doi.org/10.1093/nar/gkz964.
</details>

- <a name="cancergenenet">[CancerGeneNet](https://signor.uniroma2.it/CancerGeneNet/)</a> - CancerGeneNet is a resource that aims at linking genes that are frequently mutated in cancers to cancer phenotypes. The resource takes advantage of a curation effort aimed at embedding a large fraction of the gene products that are found altered in cancers in the cell network of causal protein relationships. Graph algorithms, in turn, allow to infer likely paths of causal interactions linking cancer associated genes to cancer phenotypes thus offering a rational framework for the design of strategies to revert disease phenotypes. CancerGeneNet bridges two interaction layers by connecting proteins whose activities are affected by cancer gene products to proteins that impact on cancer phenotypes. This is achieved by implementing graph algorithms that allow searching for graph paths that link any gene of interest to the “hallmarks of cancer”. https://signor.uniroma2.it/CancerGeneNet/ <details>
    <summary>Paper</summary>
    Iannuccelli, Marta, Elisa Micarelli, Prisca Lo Surdo, et al. “CancerGeneNet: Linking Driver Genes to Cancer Hallmarks.” Nucleic Acids Research 48, no. D1 (2020): D416–21. https://doi.org/10.1093/nar/gkz871.
</details>

- Breast cancer genes with actionable mutations according to ESMO Scale for Clinical Actionability of molecular Targets (ESCAT). Tiers I-V, X, plus A/B/C letters for level of evidence (Table 1). Tables 2-4 list actual genes and their description. <details>
    <summary>Paper</summary>
    Condorelli, R., F. Mosele, B. Verret, et al. “Genomic Alterations in Breast Cancer: Level of Evidence for Actionability According to ESMO Scale for Clinical Actionability of Molecular Targets (ESCAT).” Annals of Oncology 30, no. 3 (2019): 365–73. https://doi.org/10.1093/annonc/mdz036.
</details>

- <a name="ncg">[The Network of Cancer Genes](http://network-cancer-genes.org/)</a> - NCG contains information on duplicability, evolution, protein-protein and microRNA-gene interaction, function, expression and essentiality of 2,372 cancer genes from 273 manually curated publications. <details>
    <summary>Paper</summary>
    Repana, Dimitra, Joel Nulsen, Lisa Dressler, et al. “The Network of Cancer Genes (NCG): A Comprehensive Catalogue of Known and Candidate Cancer Genes from Cancer Sequencing Screens.” Genome Biology 20, no. 1 (2019): 1. https://doi.org/10.1186/s13059-018-1612-0.
</details>

- Cancer Gene Census (CGC), download [COSMIC](http://cancer.sanger.ac.uk/cosmic/download). [data/Census_all.csv](data/Census_allThu_Dec_3_19_52_03_2020.csv) - [The Cancer Gene Census](http://cancer.sanger.ac.uk/census), updated 2020-12-03; [data/COSMIC_genes.txt](data/COSMIC_genes.txt) - Genes sorted by the number of records associated with them, obtained using `cat Census_allThu_Dec_3_19_52_03_2020.csv  | sed '1d' | cut -f1 -d, | sort | uniq  > COSMIC_genes.txt`, updated 2020-12-03; `data/CosmicCodingMuts.vcf.gz` - VCF file of all coding mutations in the current release (release v83, 7th November 2017). <details>
    <summary>Paper</summary>
    Sondka, Zbyslaw, Sally Bamford, Charlotte G. Cole, Sari A. Ward, Ian Dunham, and Simon A. Forbes. “The COSMIC Cancer Gene Census: Describing Genetic Dysfunction across All Human Cancers.” Nature Reviews Cancer 18, no. 11 (2018): 696–705. https://doi.org/10.1038/s41568-018-0060-1.
</details>

- [data/Bailey_2018_cancer_genes.xlsx](data/Bailey_2018_cancer_genes.xlsx) - Table S1, consensus list of 110 cancer driver genes. Pan-Cancer mutation analysis. Combined use of 26 tools (https://www.cell.com/cell/fulltext/S0092-8674(18)30237-X#secsectitle0075, description of each tool in Methods) on harmonized data. 299 cancer driver genes, >3,400 putative missense driver mutations. Table S6 - excluded TCGA samples. <details>
    <summary>Paper</summary>
    Bailey, Matthew H., Collin Tokheim, Eduard Porta-Pardo, Sohini Sengupta, Denis Bertrand, Amila Weerasinghe, Antonio Colaprico, et al. “Comprehensive Characterization of Cancer Driver Genes and Mutations.” Cell 173, no. 2 (April 5, 2018): 371-385.e18. https://doi.org/10.1016/j.cell.2018.02.060.
</details>

- <a name="cr2cancer">[CR2Cancer](http://cis.hku.hk/CR2Cancer/index.php)</a> - chromatin regulator (CR) and cancer association database. Genomic, transcriptomic, proteomic, clinical, and functional information for over 400 CRs. Seven categories of knowledge, six view panels ‘Cancer Type’, ‘Function’, ‘Mutation Rate’, ‘Differential Expression’, ‘ChIP-Seq Data’ and ‘Targeted Drug’. [Download](http://cis.hku.hk/CR2Cancer/download.php) various CR data. <details>
    <summary>Paper</summary>
    Ru, Beibei, Jianlong Sun, Yin Tong, Ching Ngar Wong, Aditi Chandra, Acacia Tsz So Tang, Larry Ka Yue Chow, Wai Lam Wun, Zarina Levitskaya, and Jiangwen Zhang. “CR2Cancer: A Database for Chromatin Regulators in Human Cancer.” Nucleic Acids Research 46, no. D1 (January 4, 2018): D918–24. https://doi.org/10.1093/nar/gkx877.
</details>

- <a name="oncoscore">[OncoScore](https://bioconductor.org/packages/OncoScore/)</a> - an R package, text-mining tool that ranks genes according to their association with cancer, based on available biomedical literature. Outperforms GeneRanker. <details>
    <summary>Paper</summary>
    Piazza, Rocco, Daniele Ramazzotti, Roberta Spinelli, Alessandra Pirola, Luca De Sano, Pierangelo Ferrari, Vera Magistroni, Nicoletta Cordani, Nitesh Sharma, and Carlo Gambacorti-Passerini. “OncoScore: A Novel, Internet-Based Tool to Assess the Oncogenic Potential of Genes.” Scientific Reports 7, no. 1 (May 3, 2017): 46290. https://doi.org/10.1038/srep46290.
</details>

- [data/Tokheim_2016_cancer_driver_genes.xlsx](data/Tokheim_2016_cancer_driver_genes.xlsx) - Dataset S2: Predicted driver genes by various number of methods. 20/20+ machine learning method, ratiometric approach to predict cancer driver genes. Performance comparison of other methods, 20/20+, TUSON, OncodriveFML and MutsigCV are the top performers. https://github.com/KarchinLab/2020plus. <details>
    <summary>Paper</summary>
    Tokheim, Collin J., Nickolas Papadopoulos, Kenneth W. Kinzler, Bert Vogelstein, and Rachel Karchin. “Evaluating the Evaluation of Cancer Driver Genes.” Proceedings of the National Academy of Sciences 113, no. 50 (December 13, 2016): 14330–35. https://doi.org/10.1073/pnas.1616440113.
</details>

- <a name="oncoscape">[OncoScape](http://oncoscape.nki.nl/)</a> - Genes with oncogenic/tumor suppressor/combined scores as a sum contribution from gene expression, somatic mutations, DNA copy-number and methylation as well as data from shRNA knock-down screens. http://oncoscape.nki.nl/. <details>
    <summary>Paper</summary>
    Schlicker, Andreas, Magali Michaut, Rubayte Rahman, and Lodewyk F. A. Wessels. “OncoScape: Exploring the Cancer Aberration Landscape by Genomic Data Fusion.” Scientific Reports 6 (2016): 28103. https://doi.org/10.1038/srep28103.
</details>

- [The list of 727 cancer genes from whole-genome sequences of 560 breast cancers](data/Nik_Zainal_2016_727_cancer_genes.xlsx). <details>
    <summary>Paper</summary>
    Nik-Zainal, Serena, Helen Davies, Johan Staaf, et al. “Landscape of Somatic Mutations in 560 Breast Cancer Whole-Genome Sequences.” Nature 534, no. 7605 (2016): 47–54. https://doi.org/10.1038/nature17676.
</details>

- [data/TARGET_db_v3_02142015.xlsx](data/TARGET_db_v3_02142015.xlsx) - TARGET (tumor alterations relevant for genomics-driven therapy) is a database of genes that, when somatically altered in cancer, are directly linked to a clinical action. TARGET genes may be predictive of response or resistance to a therapy, prognostic, and/or diagnostic. https://software.broadinstitute.org/cancer/cga/target <details>
    <summary>Paper</summary>
    Van Allen, Eliezer M., Nikhil Wagle, Petar Stojanov, et al. “Whole-Exome Sequencing and Clinical Interpretation of Formalin-Fixed, Paraffin-Embedded Tumor Samples to Guide Precision Cancer Medicine.” Nature Medicine 20, no. 6 (2014): 682–88. https://doi.org/10.1038/nm.3559.
</details>

- Tumor suppressor gene database (TSGene), https://bioinfo.uth.edu/TSGene/. Download various lists of tumor suppressor genes, https://bioinfo.uth.edu/TSGene/download.cgi. <details>
    <summary>Paper</summary>
    Zhao, Min, Jingchun Sun, and Zhongming Zhao. “TSGene: A Web Resource for Tumor Suppressor Genes.” Nucleic Acids Research 41, no. D1 (2013): D970–76. https://doi.org/10.1093/nar/gks937.
</details>

- <a name="geneoncox">[geneOncoX](https://github.com/sigven/geneOncoX)</a> - Human gene annotations for the oncology domain, by [Sigve Nakken](https://github.com/sigven). Integration of multiple cancer gene annotation resources. [Tutorial](https://sigven.github.io/geneOncoX/articles/geneOncoX.html)

- [The list of cancer-related genes from the Bushman Lab](http://www.bushmanlab.org/assets/doc/allOnco_May2018.tsv). [allOnco_May2018.tsv](data/allOnco_May2018.tsv)

### Cancer gene signatures

- TNBC meta-analysis of B-cell/immunoglobulin signature (IGG: CD27, CD79A, HLA-C, IGJ, IGKC, IGL, IGLV3-25, IL2RG, CXCL8, LAX1, NTN3, PIM2, POU2AF1, TNFRSF17). Bulk RNA-seq, seven cohorts: SCAN-B (N = 874), BrighTNess (n = 482), CALGB-40603 (n = 389), [METABRIC](#metabric) (n = 267), TCGA (n = 118), GSE58812 (n = 107), GSE21653 (n = 67). Associated with improved EFS, OS, predictive of recurrence and death. Supplementary - download links, Methods - preprocessing. <details>
    <summary>Paper</summary>
    Conte, Benedetta, Fara Brasó-Maristany, Adela Rodríguez Hernández, Tomás Pascual, Guillermo Villacampa, Francesco Schettini, Maria J. Vidal Losada, et al. “A 14-Gene B-Cell Immune Signature in Early-Stage Triple-Negative Breast Cancer (TNBC): A Pooled Analysis of Seven Studies.” eBioMedicine 102 (April 2024): 105043. https://doi.org/10.1016/j.ebiom.2024.105043.
</details>

- Short-term TGFBR inhibition (mimicking decrease in TGFB pathway activity after pregnancy, p27+ progenitors) of prepubertal ACI inbred and Sprague Dawley outbred rats prevents estrogen- and carcinogen-induced breast cancer by likely increasing and depleting the pool of epithelial subpopulation of secretory basal cells (SBCs) with progenitor features. Bulk, scRNA-seq (10X Genomics, CellRanger, Seurat, monocle3, liana, more methods), SBC signature (336 genes, [Supplementary Data 7](https://www.nature.com/articles/s41467-022-35043-5#Sec27)), reanalysis of [GSE106273](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106273) and [GSE161529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161529). [GitHub](https://github.com/csimona/tumor-prevention-rat-scRNAseq), scRNA-seq data at [GSE184095](https://0-www-ncbi-nlm-nih-gov.brum.beds.ac.uk/geo/query/acc.cgi?acc=GSE184095), R data object at [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7293642.svg)](https://doi.org/10.5281/zenodo.7293642). Great [Tweetorial](https://twitter.com/simocristea/status/1600578512578035733?s=20&t=CgDFM9JAFhVjliIps8QucQ) by [Simona Cristea](https://twitter.com/simocristea). [Polyak_2022_SBC_genes.xlsx](data/Polyak_2022_SBC_genes.xlsx) <details>
    <summary>Paper</summary>
    Alečković, Maša, Simona Cristea, Carlos R. Gil Del Alcazar, Pengze Yan, Lina Ding, Ethan D. Krop, Nicholas W. Harper, et al. “Breast Cancer Prevention by Short-Term Inhibition of TGFβ Signaling.” Nature Communications 13, no. 1 (December 7, 2022): 7558. https://doi.org/10.1038/s41467-022-35043-5.
</details>

- Epithelial-mesenchymal consensus signature from 266 scRNA-seq datasets, 8 cancer types. Includes 11 EMT gene sets. [Supplementary tables](https://www.science.org/doi/10.1126/sciadv.abi7640), 1 - 328 Conserved EMP Signature; 2 - 128 Malignant-specific EMP genes. <details>
    <summary>Paper</summary>
    Cook, David P., and Barbara C. Vanderhyden. “Transcriptional Census of Epithelial-Mesenchymal Plasticity in Cancer.” Science Advances 8, no. 1 (2022): eabi7640. https://doi.org/10.1126/sciadv.abi7640.
</details>

## Cancer driver mutations

For general variant interpretation databases, see [SNP_notes/SNP annotations](https://github.com/mdozmorov/SNP_notes#snp-annotations)

- Resources / databases for clinical interpretation of cancer variants, by Malachi Griffith, https://www.biostars.org/p/403117/

## Cancer mutational signatures

- <a name="metamutationalsigs">[MetaMutationalSigs](https://github.com/EESI/MetaMutationalSigs)</a> - mutational signature analysis, aggregate and visualize results from different packages. Intro into mutational signatures, methods for signature analysis. Four signature refitting packages ([DeconstructSigs](#deconstructsigs), MutationalPatterns, Sigfit, [Sigminer](#sigminer)). Input - VCF files. Output - heatmaps, csv tables. <details>
    <summary>Paper</summary>
    Pandey, Palash, Sanjeevani Arora, and Gail L. Rosen. “MetaMutationalSigs: Comparison of Mutational Signature Refitting Results Made Easy.” Bioinformatics 38, no. 8 (2022): 2344–47. https://doi.org/10.1093/bioinformatics/btac091.
</details>

- <a name="sigminer">[sigminer](https://github.com/ShixiangWang/sigminer)</a> - an R package for SNP, CNV, DBS, InDel signature extraction from whole-exome data. NMF-based. Tested on tumor-normal prostate cancer data. https://github.com/ShixiangWang/sigminer. <details>
    <summary>Paper</summary>
    Wang, Shixiang, Huimin Li, Minfang Song, et al. “Copy Number Signature Analysis Tool and Its Application in Prostate Cancer Reveals Distinct Mutational Processes and Clinical Outcomes.” PLOS Genetics 17, no. 5 (2021): e1009557. https://doi.org/10.1371/journal.pgen.1009557.
</details>

- <a name="cancersign">[CANCERSIGN](https://github.com/ictic-bioinformatics/CANCERSIGN)</a> - identifies 3-mer and 5-mer mutational signatures, clusters samples by signatures. Based on the Alexandrov method, Non-negative matrix factorization, explanation. Other tools - SomaticSignatures, SigneR, [deconstructSigs](#deconstructsigs), compared in Table 1. https://github.com/ictic-bioinformatics/CANCERSIGN. <details>
    <summary>Paper</summary>
    Bayati, Masroor, Hamid R. Rabiee, Mehrdad Mehrbod, et al. “CANCERSIGN: A User-Friendly and Robust Tool for Identification and Classification of Mutational Signatures and Patterns in Cancer Genomes.” Scientific Reports 10, no. 1 (2020): 1286. https://doi.org/10.1038/s41598-020-58107-2.
</details>

- <a name="signatureanalyzer">[SignatureAnalyzer](https://github.com/getzlab/SignatureAnalyzer)</a> - Updated SignatureAnalyzer-GPU with mutational spectra & RNA expression compatibility. <details>
    <summary>Paper</summary>
    Taylor-Weiner, Amaro, François Aguet, Nicholas J. Haradhvala, et al. “Scaling Computational Genomics to Millions of Individuals with GPUs.” Genome Biology 20, no. 1 (2019): 228. https://doi.org/10.1186/s13059-019-1836-7.
</details>

- <a name="deconstructsigs">[deconstructSigs](https://github.com/raerose01/deconstructSigs)</a> - Contribution of known SNP cancer mutation signatures to tumor samples. Data from Alexandrov, COSMIC, others. https://github.com/raerose01/deconstructSigs <details>
    <summary>Paper</summary>
    Rosenthal, Rachel, Nicholas McGranahan, Javier Herrero, Barry S. Taylor, and Charles Swanton. “deconstructSigs: Delineating Mutational Processes in Single Tumors Distinguishes DNA Repair Deficiencies and Patterns of Carcinoma Evolution.” Genome Biology 17, no. 1 (2016): 31. https://doi.org/10.1186/s13059-016-0893-4.
</details>

## Databases

- <a name="scancerrna">[SCancerRNA](http://www.scancerrna.com/BioMarker/index.html)</a> - database of cancer-specific non-coding RNA biomarkers (lncRNA, miRNA, piRNA, snoRNA). 13,381 entries, 7,813 published studies, 219 human cancer subtypes. Also, 1,897 genes corresponding to 2,018 ncRNA biomarkers for 19 cancer types, 28 scRNA-seq datasets. Other resources - BBCancer, Lnc2Cancer, miRandola, HMDD. Search and browse by type, function, tissue, clinical parameters. <details>
    <summary>Paper</summary>
    Guo, Hongzhe, Liyuan Zhang, Xinran Cui, Liang Cheng, Tianyi Zhao, and Yadong Wang. “SCancerRNA: Expression at the Single-Cell Level and Interaction Resource of Non-Coding RNA Biomarkers for Cancers.” Genomics, Proteomics & Bioinformatics 22, no. 3 (2024): qzae023. https://doi.org/10.1093/gpbjnl/qzae023.
</details>

- <a name="cbioportal">[cBioPortal](http://www.cbioportal.org/)</a> - The cBioPortal for Cancer Genomics provides visualization, analysis and download of large-scale cancer genomics data sets. OncoPrint mutation plots, differential expression, coexpression, survival. Compare gene expression with copy number variation. http://www.cbioportal.org/ <details>
    <summary>Paper</summary>
    de Bruijn, Ino, Ritika Kundra, Brooke Mastrogiacomo, et al. “Analysis and Visualization of Longitudinal Genomic and Clinical Data from the AACR Project GENIE Biopharma Collaborative in cBioPortal.” Cancer Research 83, no. 23 (2023): 3861–67. https://doi.org/10.1158/0008-5472.CAN-23-0816.

    Gao, Jianjiong, Bülent Arman Aksoy, Ugur Dogrusoz, et al. “Integrative Analysis of Complex Cancer Genomics and Clinical Profiles Using the cBioPortal.” Science Signaling 6, no. 269 (2013): pl1. https://doi.org/10.1126/scisignal.2004088.

    Cerami, Ethan, Jianjiong Gao, Ugur Dogrusoz, et al. “The cBio Cancer Genomics Portal: An Open Platform for Exploring Multidimensional Cancer Genomics Data.” Cancer Discovery 2, no. 5 (2012): 401–4. https://doi.org/10.1158/2159-8290.CD-12-0095.
</details>

- [Single-cell RNA-seq pan-cancer analysis of tumor microenvironment](https://gist-fgl.github.io/sc-caf-atlas/#). Public and in-house scRNA-seq data across 10 solid cancer types, 10X Genomics. Cancer-associated fibroblasts (CAFs), three types distinctly interacting with tumor endothelial cells (TECs), tumor-associated macrophages (TAMs). Batch correction (the RunFastMNN function in SeuratWrappers package), Scrublet, CellphoneDB, Monocle, GSVA. [GitHub](https://github.com/Xiaxy-XuLab/PanCAF). <details>
    <summary>Paper</summary>
    Luo, Han, Xuyang Xia, Li-Bin Huang, Hyunsu An, Minyuan Cao, Gyeong Dae Kim, Hai-Ning Chen, et al. “Pan-Cancer Single-Cell Analysis Reveals the Heterogeneity and Plasticity of Cancer-Associated Fibroblasts in the Tumor Microenvironment.” Nature Communications 13, no. 1 (November 4, 2022): 6619. https://doi.org/10.1038/s41467-022-34395-2.
</details>

- <a name="tcsa">[The Cancer Surfaceome Atlas](http://fcgportal.org/TCSA/)</a> - a catalog of cancer-specific cell-surface proteins (SPs, 3,567 total). Integration of single-cell and bulk genomics, functional studies and target actionability (24 resources), characterizing their expression patterns, genomic alterations, essentiality, receptor-ligand interactions, therapeutic potential. Integrated data from 9 resources using a weighted vote approach (gene-encoding SPs, GESP score >= 4), filtering out intracellular, nuclear, mitochondrial membrane proteins. Protein and mRNA expression correlate. GESPs tend to be expressed in cancers, hard to define cancer-specific. Most GESPs are non-essential. [40 supplementary tables](https://www.nature.com/articles/s43018-021-00282-w#Sec33) - list of resources, list of the GESPs in the human genome, list of pairs identified for iCAR-T strategy, GESPs driven by copy number alterations, GESP fusion events, receptor-ligand interactions, drugs targeting GESPs, cancer-specific summaries. <details>
    <summary>Paper</summary>
    Hu, Zhongyi, Jiao Yuan, Meixiao Long, Junjie Jiang, Youyou Zhang, Tianli Zhang, Mu Xu, et al. “The Cancer Surfaceome Atlas Integrates Genomic, Functional and Drug Response Data to Identify Actionable Targets.” Nature Cancer 2, no. 12 (December 13, 2021): 1406–22. https://doi.org/10.1038/s43018-021-00282-w.
</details>

- Sherlock-Lung study, lung cancer in never smokers. WGS of 232 normal and tumor paired sequencing, RNA-seq, histopathological images. Three major subtypes (piano, mezzo-forte, forte), detailed genomic characterization. [dbGAP phs001697.v1.p1](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001697.v1.p1), [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171415) - RNA-seq, [Episphere](https://episphere.github.io/svs/#imageTag=Slide-0027830_Y561170_1002408.svs&imageNslcId=NSLC-0245) - images. <details>
    <summary>Paper</summary>
    Zhang, Tongwu, Philippe Joubert, Naser Ansari-Pour, Wei Zhao, Phuc H. Hoang, Rachel Lokanga, Aaron L. Moye, et al. “Genomic and Evolutionary Classification of Lung Cancer in Never Smokers.” Nature Genetics 53, no. 9 (September 2021): 1348–59. https://doi.org/10.1038/s41588-021-00920-0.
</details>

- <a name="ucscxenashiny">[UCSCXenaShiny](https://CRAN.R-project.org/package=UCSCXenaShiny)</a> - Shiny interface to cancer omics data (TCGA, [CCLE](#ccle), [PCAWG](#pcawg)) and analysis (comparison/association of molecular profiles, association with tumor/immune features or drug response, survival analysis, drug response differences). [GitHub](https://github.com/openbiox/UCSCXenaShiny), [Docker](https://hub.docker.com/r/shixiangwang/ucscxenashiny). <details>
    <summary>Paper</summary>
    Wang, Shixiang, Yi Xiong, Longfei Zhao, Kai Gu, Yin Li, Fei Zhao, Jianfeng Li, et al. “UCSCXenaShiny: An R/CRAN Package for Interactive Analysis of UCSC Xena Data.” Bioinformatics 38, no. 2 (2022): 527–29. https://doi.org/10.1093/bioinformatics/btab561.
</details>

- <a name="abc-model">[Activity-by-Contact (ABC) Model](https://www.engreitzlab.org/resources/)</a> predicting SNP-enhancer regulatory pairs. [Predictions](ftp://ftp.broadinstitute.org/outgoing/lincRNA/ABC/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt.gz) in 131 cell types and tissues (all element-gene connections with ABC scores >= 0.015). [GitHub](https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction). <details>
    <summary>Paper</summary>
    Nasser, Joseph, Drew T. Bergman, Charles P. Fulco, et al. “Genome-Wide Enhancer Maps Link Risk Variants to Disease Genes.” Nature 593, no. 7858 (2021): 238–43. https://doi.org/10.1038/s41586-021-03446-x.

    Fulco, Charles P., Joseph Nasser, Thouis R. Jones, et al. “Activity-by-Contact Model of Enhancer–Promoter Regulation from Thousands of CRISPR Perturbations.” Nature Genetics 51, no. 12 (2019): 1664–69. https://doi.org/10.1038/s41588-019-0538-0.
</details>

- <a name="project-score">[The Project Score](https://score.depmap.sanger.ac.uk/)</a> database, genes required for cancer cell fitness, from genome-wide CRISPR-Cas9 dropout screening data in annotated cancer cell lines. The fitness effect of 18,009 genes across 323 cancer cell models. Data exploration for gene, cancer, tissue, identify and rank candidate drug targets. Links to other resources. Download, API access. [Documentation](https://depmap.sanger.ac.uk/documentation/). <details>
    <summary>Paper</summary>
    Dwane, Lisa, Fiona M Behan, Emanuel Gonçalves, Howard Lightfoot, Wanjuan Yang, Dieudonne van der Meer, Rebecca Shepherd, Miguel Pignatelli, Francesco Iorio, and Mathew J Garnett. “Project Score Database: A Resource for Investigating Cancer Cell Dependencies and Prioritizing Therapeutic Targets.” Nucleic Acids Research 49, no. D1 (January 8, 2021): D1365–72. https://doi.org/10.1093/nar/gkaa882.
</details>

- <a name="encodec">[ENCODEC](http://encodec.encodeproject.org/)</a> - integrative ENCODE resource for cancer genomics. Integrating multiple technologies (eCLIP, Hi-C, STARR-seq, other ENCODE data). Integrated annotation where genes are linked to noncoding regulatory elements (Extended genes). Enables prioritization of key regulators, noncoding elements, variants associated with oncogenes. Downloadable annotation data, cell type-specific extended gene definition, annotated enhancer peaks, cell type-specific and merged networks. <details>
    <summary>Paper</summary>
    Zhang, Jing, Donghoon Lee, Vineet Dhiman, Peng Jiang, Jie Xu, Patrick McGillivray, Hongbo Yang, et al. “An Integrative ENCODE Resource for Cancer Genomics.” Nature Communications 11, no. 1 (December 2020): 3696. https://doi.org/10.1038/s41467-020-14743-w.
</details>

- <a name="xena">[Xena](http://xena.ucsc.edu/)</a> platform visualization capabilities ([Xena Browser](https://xenabrowser.net/)). Data description, public and private (for user data analysis) [Xena Hubs](https://xenabrowser.net/hub/). Survival analysis, tumor-normal expression comparison, gene expression-clinical associations, data download. <details>
    <summary>Paper</summary>
    Goldman, Mary J., Brian Craft, Mim Hastie, et al. “Visualizing and Interpreting Cancer Genomics Data via the Xena Platform.” Nature Biotechnology 38, no. 6 (2020): 675–78. https://doi.org/10.1038/s41587-020-0546-8.
</details>

- <a name="ucscxenatools">[UCSCXenaTools](https://cran.r-project.org/web/packages/UCSCXenaTools/)</a> - An R package downloading and exploring data from [UCSC Xena](#xena) data hubs. [GitHub](https://github.com/ShixiangWang/UCSCXenaTools). <details>
    <summary>Paper</summary>
    Wang, Shixiang, and Xuesong Liu. “The UCSCXenaTools R Package: A Toolkit for Accessing Genomics Data from UCSC Xena Platform, from Cancer Multi-Omics to Single-Cell RNA-Seq.” Journal of Open Source Software 4, no. 40 (2019): 1627. https://doi.org/10.21105/joss.01627.
</details>

- <a name="metagxdata">[MetaGxData](https://github.com/bhklab/MetaGxData)</a> package containing breast and ovarian cancer data, microarray- and RNA-seq gene expression and clinical annotations. Scripts to conduct genome-wide survival analysis for all genes. https://github.com/bhklab/MetaGxData. <details>
    <summary>Paper</summary>
    Gendoo, Deena M. A., Michael Zon, Vandana Sandhu, et al. “MetaGxData: Clinically Annotated Breast, Ovarian and Pancreatic Cancer Datasets and Their Use in Generating a Multi-Cancer Gene Signature.” Scientific Reports 9, no. 1 (2019): 8770. https://doi.org/10.1038/s41598-019-45165-4.
</details>

- <a name="ccle">[CCLE2 data](https://portals.broadinstitute.org/ccle/data)</a> - CCLE characterization using sequencing technologies. Data described: RNA splicing, DNA methylation, Histone modification, miRNA expression, RPPA for 1,072 cell lines. Data availability: https://portals.broadinstitute.org/ccle/data, https://depmap.org/portal/download/. <details>
    <summary>Paper</summary>
    Ghandi, Mahmoud, Franklin W. Huang, Judit Jané-Valbuena, Gregory V. Kryukov, Christopher C. Lo, E. Robert McDonald, Jordi Barretina, et al. “Next-Generation Characterization of the Cancer Cell Line Encyclopedia.” Nature 569, no. 7757 (2019): 503–8. https://doi.org/10.1038/s41586-019-1186-3.
</details>

- <a name="ante">`Oncobox Atlas of Normal Tissue Expression (ANTE)`</a> - age-annotated RNA-seq from 142 solid tissue samples representing 20 organs from healthy human postmortem donors of different ages. Blood samples from 17 healthy volunteers. Integration with normal data with age from other databases (TCGA, ENCODE). Processed data at [GSE120795](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120795) and [FigShare](https://doi.org/10.6084/m9.figshare.c.4270817). <details>
    <summary>Paper</summary>
    Suntsova, Maria, Nurshat Gaifullin, Daria Allina, Alexey Reshetun, Xinmin Li, Larisa Mendeleeva, Vadim Surin, et al. “Atlas of RNA Sequencing Profiles for Normal Human Tissues.” Scientific Data 6, no. 1 (December 2019): 36. https://doi.org/10.1038/s41597-019-0043-4.
</details>

- <a name="mioncocirc">[MiOncoCirc](https://mioncocirc.github.io/download/)</a> - cancer-oriented circRNA database. Exome-capture RNA-seq protocol achieves better enrichment for circRNAs than Ribo-Zero and RNase R protocols. CIRCExplorer pipeline. Data: https://mioncocirc.github.io/download/. <details>
    <summary>Paper</summary>
    Vo, Josh N., Marcin Cieslik, Yajia Zhang, Sudhanshu Shukla, Lanbo Xiao, Yuping Zhang, Yi-Mi Wu, et al. “The Landscape of Circular RNA in Cancer.” Cell 176, no. 4 (February 2019): 869-881.e13. https://doi.org/10.1016/j.cell.2018.12.021.
</details>

- <a name="tumorfusions">[TUMOR FUSION GENE DATA PORTAL](https://tumorfusions.org/)</a> by the Jackson Lab, obtained using PRADA pipeline. Online only <details>
    <summary>Paper</summary>
    Hu, Xin, Qianghu Wang, Ming Tang, et al. “TumorFusions: An Integrative Resource for Cancer-Associated Transcript Fusions.” Nucleic Acids Research 46, no. D1 (2018): D1144–49. https://doi.org/10.1093/nar/gkx1018.
</details>

- <a name="depmap">[DepMap](https://depmap.org/portal/depmap/)</a> - Large-scale RNAi screen for cancer vulnerability genes in 501 cell lines from 20 cancers, shRNA silencing \~17,000 genes. DEMETER - Modeling and removal of shRNA off-target effects. 6 sigma cutoff of DEMETER scores to identify 769 differential gene dependencies. ATLANTIS model to predict other genes - MDPs, marker dependency pairs. Main data portal: https://depmap.org/portal/download/. [Story 1](https://www.broadinstitute.org/news/mapping-cancers-vulnerabilities), [Story 2](http://news.harvard.edu/gazette/story/2017/07/first-draft-of-genome-wide-cancer-dependency-map-released/), [Story 3](https://depmap.org/rnai/index). [Supplemental tables](https://www.sciencedirect.com/science/article/pii/S0092867417306517?via%3Dihub#app2), `DepMap_TableS3_DependencyCorrelation.csv` - Table S3. Gene Dependency-Dependency Correlations, pairs of genes essential for proliferation/viability. Columns: Gene symbol 1, Gene symbol 2, correlation (r), z_score. [Source](https://ars.els-cdn.com/content/image/1-s2.0-S0092867417306517-mmc3.csv). <details>
    <summary>Paper</summary>
    Tsherniak, Aviad, Francisca Vazquez, Phil G. Montgomery, Barbara A. Weir, Gregory Kryukov, Glenn S. Cowley, Stanley Gill, et al. “Defining a Cancer Dependency Map.” Cell 170, no. 3 (2017): 564–576.e16. https://doi.org/10.1016/j.cell.2017.06.010.
</details>

- MSK-IMPACT study. Deep sequencing of 341-410 genes in 10,000 samples in multiple cancers. Focus on mutations, copy number alterations, fusions. Data at http://www.cbioportal.org/study?id=msk_impact_2017#summary, downloadable, includes clinical data for survival analysis. <details>
    <summary>Paper</summary>
    Zehir, Ahmet, Ryma Benayed, Ronak H Shah, Aijazuddin Syed, Sumit Middha, Hyunjae R Kim, Preethi Srinivasan, et al. “Mutational Landscape of Metastatic Cancer Revealed from Prospective Clinical Sequencing of 10,000 Patients.” Nature Medicine 23, no. 6 (May 8, 2017): 703–13. https://doi.org/10.1038/nm.4333.
</details>

- [RNA-seq of 675 commonly used human cancer cell lines](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-2706) <details>
    <summary>Paper</summary>
    Klijn, Christiaan, Steffen Durinck, Eric W. Stawiski, et al. “A Comprehensive Transcriptional Portrait of Human Cancer Cell Lines.” Nature Biotechnology 33, no. 3 (2015): 306–12. https://doi.org/10.1038/nbt.3080.
</details>

- <a name="mitelman">[Mitelman Database of Chromosome Aberrations and Gene Fusions in Cancer](https://mitelmandatabase.isb-cgc.org/)</a>

- [nstd186 (NCBI Curated Common Structural Variants)](https://www.ncbi.nlm.nih.gov/dbvar/studies/nstd186/) - hg19 genomic coordinates of variant regions

- <a name="refine-bio">[Refine.bio](https://www.refine.bio/)</a> harmonizes petabytes of publicly available biological data into ready-to-use datasets for cancer researchers and AI/ML scientists. https://www.refine.bio/. Documentation, http://docs.refine.bio/en/latest/, GitHub, https://github.com/AlexsLemonade/refinebio.

### TCGA PanCancer

- <a name="pcawg">[PCAWG](http://docs.icgc.org/pcawg/)</a> - The PCAWG study is an international collaboration to identify common patterns of mutation in more than 2,800 cancer whole genomes from the International Cancer Genome Consortium. The project produced a large amount of data of many types, including simple somatic mutations (SNVs, MNVs and small INDELs), large-scale somatic structural variations, copy number alterations, germline variations, RNA expression profiles, gene fusions, and phenotypic annotations. PCAWG data have been imported, processed and made available in the following four major online resources for download and exploration by cancer researchers worldwide. http://docs.icgc.org/pcawg/. <details>
    <summary>Paper</summary>
    Goldman, Mary J., Junjun Zhang, Nuno A. Fonseca, et al. “A User Guide for the Online Exploration and Visualization of PCAWG Data.” Nature Communications 11, no. 1 (2020): 3400. https://doi.org/10.1038/s41467-020-16785-6.
</details>

- Catalog of cancer-associated gene alterations. [PCAWG](#pcawg), ICGC and TCGA data analysis. Somatic alterations change gene expression, associated with splicing. Massive analysis results, figures, tables. [All data links](https://www.nature.com/articles/s41586-020-1970-0#data-availability), [All supplementary tables](https://www.nature.com/articles/s41586-020-1970-0#Sec54) - S1 - characteristics of all samples, covariates. S5 - somatic eGenes, 649 eQTLs, coordinates, genes, p-values, effect sizes. <details>
    <summary>Paper</summary>
    Calabrese, Claudia, Natalie R. Davidson, Deniz Demircioğlu, et al. “Genomic Basis for RNA Alterations in Cancer.” Nature 578, no. 7793 (February 2020): 129–36. https://doi.org/10.1038/s41586-020-1970-0.
</details>

- Whole genome analysis of 2,658 genomes and matching normal tissues across 38 tumor types. ICGC ([PCAWG](#pcawg)) & TCGA. Computational pipeline at [Dockstore](https://dockstore.org/organizations/PCAWG/collections/PCAWG), visualization at [UCSC Xena](https://xenabrowser.net/datapages/?hub=https://pcawg.xenahubs.net:443), in-depth data analysis at [PCAWG Scout](https://pcawgscout.bsc.es/), [Chromothripsis explorer](http://compbio.med.harvard.edu/chromothripsis/). [Data landing page](https://dcc.icgc.org/releases/PCAWG/). <details>
    <summary>Paper</summary>
    The ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. “Pan-Cancer Analysis of Whole Genomes.” Nature 578, no. 7793 (February 2020): 82–93. https://doi.org/10.1038/s41586-020-1969-6.
</details>

- Pan-cancer analysis of somatic noncoding driver mutations. Raw data: https://docs.icgc.org/pcawg/data/, Processed data: https://dcc.icgc.org/releases/PCAWG/drivers, significantly recurring breakpoints and juxtapositions http://www.svscape.org/. Extended data figures and tables should be considered individually https://www.nature.com/articles/s41586-020-1965-x#additional-information. <details>
    <summary>Paper</summary>
    Rheinbay, Esther, Morten Muhlig Nielsen, Federico Abascal, et al. “Analyses of Non-Coding Somatic Drivers in 2,658 Cancer Whole Genomes.” Nature 578, no. 7793 (February 2020): 102–11. https://doi.org/10.1038/s41586-020-1965-x.
</details>

- Pan-cancer study of metastatic solid tumour genomes, including whole-genome sequencing data for 2,520 pairs of tumour and normal tissue. Cancer-specific genomic variants, GATK/Strelka/Manta/MutationalPatterns/MSIseq. [Online data](https://database.hartwigmedicalfoundation.nl/) and processed [Supplementary tables](https://www.nature.com/articles/s41586-019-1689-y#Sec25) with processed data. Table 4 - Recurring amplifications (a) and deletions (b) and associated target genes; Table 5 - Somatic driver catalogue; Table 6 - Germline driver catalogue; Table 7 - Gene Fusions; Table 9 - Actionable mutations. [Priestley_2019_PanCancer](data/Priestley_2019_PanCancer) data folder. <details>
    <summary>Paper</summary>
    Priestley, Peter, Jonathan Baber, Martijn P. Lolkema, Neeltje Steeghs, Ewart de Bruijn, Charles Shale, Korneel Duyvesteyn, et al. “Pan-Cancer Whole-Genome Analyses of Metastatic Solid Tumours.” Nature 575, no. 7781 (2019): 210–16. https://doi.org/10.1038/s41586-019-1689-y.
</details>

- Alternative promoter activity in >18K RNA-seq samples of 42 cancer types ([PCAWG](#pcawg), TCGA, GTEx). Tissue/cancer-specific deregulation, isoform diversity, variation in alternative promoters is associated with survival. H3K4me3 as a marker of active promoters. [proActiv R package](https://goekelab.github.io/proActiv/) for estimation of promoter activity from RNA-seq data. [Tweet](https://twitter.com/JonathanGoeke/status/1317281194321485824?s=20). [Supplementary Material](https://www.cell.com/cell/fulltext/S0092-8674(19)30906-7#supplementaryMaterial): [Table S1](https://www.cell.com/cms/10.1016/j.cell.2019.08.018/attachment/92de2589-ad5c-4f91-afa7-d8f8f1890496/mmc1.xlsx) - The Transcript IDs with Corresponding Transcription Start Site IDs, Promoter IDs, and Gene IDs According to Gencode (Release 19) Annotations; [Table S2](https://www.cell.com/cms/10.1016/j.cell.2019.08.018/attachment/aea71664-9e6b-4168-aabd-059e14144197/mmc2.xlsx) - The Transcription Start Site Coordinates for the Compiled Promoters (hg19); [Table S5](https://www.cell.com/cms/10.1016/j.cell.2019.08.018/attachment/7df09a9c-9234-45b5-b39e-b656f85b0c80/mmc5.xlsx) - The Complete List of Alternative Promoters, Including Tissue-Specific, Cancer-Associated, Multi-cancer-Associated, BRCA Molecular-Subtype-Associated, and Pan-Cancer-Associated Alternative Promoters; [Table S7](https://www.cell.com/cms/10.1016/j.cell.2019.08.018/attachment/f8263752-862b-49e4-8792-064062551b55/mmc7.xlsx) - Promoters that Are Significantly Associated with Patient Survival, Related to Figures 5 and S5. <details>
    <summary>Paper</summary>
    Demircioğlu, Deniz, Engin Cukuroglu, Martin Kindermans, Tannistha Nandi, Claudia Calabrese, Nuno A. Fonseca, André Kahles, et al. “A Pan-Cancer Transcriptome Analysis Reveals Pervasive Regulation through Alternative Promoters.” Cell 178, no. 6 (2019): 1465–1477.e17. https://doi.org/10.1016/j.cell.2019.08.018.
</details>

- Pan-Cancer atlas of alternative splicing events, called using SplAdder. Data in GFF3, HDF5, TXT formats: https://gdc.cancer.gov/about-data/publications/PanCanAtlas-Splicing-2018. <details>
    <summary>Paper</summary>
    Kahles, André, Kjong-Van Lehmann, Nora C. Toussaint, Matthias Hüser, Stefan G. Stark, Timo Sachsenberg, Oliver Stegle, et al. “Comprehensive Analysis of Alternative Splicing Across Tumors from 8,705 Patients.” Cancer Cell 34, no. 2 (August 2018): 211-224.e6. https://doi.org/10.1016/j.ccell.2018.07.001.
</details>

- Papers and supplementary data from PanCancer publications. Clinical annotations, RNA-seq counts, RPPA, Methylation, miRNA, copy number, mutations in .maf format, [ABSOLUTE](#absolute) purity estimates. https://gdc.cancer.gov/about-data/publications/pancanatlas. An overview of PanCancer Atlas. <details>
    <summary>Paper</summary>
    Ding, Li, Matthew H. Bailey, Eduard Porta-Pardo, Vesteinn Thorsson, Antonio Colaprico, Denis Bertrand, David L. Gibbs, et al. “Perspective on Oncogenic Processes at the End of the Beginning of Cancer Genomics.” Cell 173, no. 2 (April 5, 2018): 305-320.e10. https://doi.org/10.1016/j.cell.2018.03.033.
</details>

- TCGA MC3 variant calling project. Eight variant callers. Protocols for filtering samples, variants. Public and controlled access MAF files at https://gdc.cancer.gov/about-data/publications/mc3-2017. <details>
    <summary>Paper</summary>
    Ellrott, Kyle, Matthew H. Bailey, Gordon Saksena, Kyle R. Covington, Cyriac Kandoth, Chip Stewart, Julian Hess, et al. “Scalable Open Science Approach for Mutation Calling of Tumor Exomes Using Multiple Genomic Pipelines.” Cell Systems 6, no. 3 (March 2018): 271-281.e7. https://doi.org/10.1016/j.cels.2018.03.002.
</details>

- ATAC-seq data in 410 tumor samples from TCGA (23 cancer types). Correlation with gene expression predicts distal interactions. 18 clusters by cancer type. Data: hg19 coordinates of pan-cancer and BRCA-specific ATAC-seq peaks (Data S2), eQTLs (Data S5), peak-to-gene and enhancer-to-gene links (Data S7), and more https://gdc.cancer.gov/about-data/publications/ATACseq-AWG. <details>
    <summary>Paper</summary> 
    Corces, M. Ryan, Jeffrey M. Granja, Shadi Shams, Bryan H. Louie, Jose A. Seoane, Wanding Zhou, Tiago C. Silva, et al. “The Chromatin Accessibility Landscape of Primary Human Cancers.” Edited by Rehan Akbani, Christopher C. Benz, Evan A. Boyle, Bradley M. Broom, Andrew D. Cherniack, Brian Craft, John A. Demchok, et al. Science 362, no. 6413 (2018): eaav1898. https://doi.org/10.1126/science.aav1898.
</details>

- The Pan-Cancer analysis by TCGA consortium, all papers. https://www.cell.com/pb-assets/consortium/pancanceratlas/pancani3/index.html

### Pediatric

- <a name="scpca">[ScPCA](https://scpca.alexslemonade.org)</a> - sc/snRNA-seq from pediatric tumor samples. Over 700 samples, 55 cancer types. Includes other data (bulk RNA-seq, spatial, CITE-seq). Metadata (age (Human Developmental Stages Ontology [HSapDv](https://bioportal.bioontology.org/ontologies/HSAPDV)), sex (Phenotype And Trait Ontology [PATO](https://obofoundry.org/ontology/pato.html)), diagnosis ([MONDO](https://mondo.monarchinitiative.org/) disease ontology), tissue [UBERON](https://www.ebi.ac.uk/ols4/ontologies/uberon), ethnicity (The Human Ancestry Ontology [HAncestro](https://ebispot.github.io/hancestro/))). [scpca-nf](https://github.com/AlexsLemonade/scpca-nf) Nextflow pipeline, alevin-fry, processes various data modalities. [miQC](https://bioconductor.org/packages/miQC/) R package for scRNA QC. Cells annotated by consensus of SingleR (celldex::BlueprintEncodeData), CellAssign (PanglaoDB), Scimilarity. CNV estimation with inferCNV. OpenScPCA cell-type annotations for tumor cell annotations. Downloads as SingleCellExperiment, AnnData (zellkonverter::writeH5AD(), compatible with CELLxGENE, Kana) objects, not batch corrected. [ScPCAr](https://alexslemonade.github.io/ScPCAr/) R package for programmatic access. <details>
    <summary>Paper</summary>
    Hawkins, Allegra G., Joshua A. Shapiro, Stephanie J. Spielman, et al. “The Single-Cell Pediatric Cancer Atlas: Data Portal and Open-Source Tools for Single-Cell Transcriptomics of Pediatric Tumors.” Cell Genomics 6, no. 7 (2026): 101283. https://doi.org/10.1016/j.xgen.2026.101283.
</details>

- Neuroblastoma genomics (WES, low-coverage WGS), transcriptomics, and drug screening (200 compounds, IC50) [data resource](https://hgserver1.amc.nl/cgi-bin/r2/main.cgi?dscope=pmcnb_dco&option=about_dscope). 19 cell lines, 15 organoids. Data download: http://r2platform.com/pmc_nb_drugs. <details>
    <summary>Paper</summary>
    Langenberg, Karin P.S., Sander R. van Hooff, Bianca Koopmans, et al. “Exploring High-Throughput Drug Sensitivity Testing in Neuroblastoma Cell Lines and Patient-Derived Tumor Organoids in the Era of Precision Medicine.” European Journal of Cancer 218 (2025): 115275. https://doi.org/10.1016/j.ejca.2025.115275.
</details>

- <a name="openpedcan">[OpenPedCan](https://github.com/d3b-center/OpenPedCan-analysis)</a> analysis workflow. Aggregates data from TARGET, PPTC, PBTA, CPTAC, more. Data description. Gabriella Miller Kids First workflows to harmonize WGS, WXS, RNA-seq, and targeted sequencing datasets to include SNVs, InDels, CNVs, SVs, gene expression, fusion, and splice variants. <details>
    <summary>Paper</summary>
    Geng, Zhuangzhuang, Eric Wafula, Ryan J Corbett, et al. “The Open Pediatric Cancer Project.” GigaScience 14 (2025): giaf093. https://doi.org/10.1093/gigascience/giaf093.
</details>

- <a name="htan">[Human Tumor Atlas](https://humantumoratlas.org/)</a> - a data and visualization resource for neuroblastoma research, bulk and single cell RNA-seq data, whole exome sequencing, DNA methylation profiling, spatial transcriptomics and proteomics. From transcriptomics - three malignant cell states that resembled sympathoblasts and more differentiated adrenergic cells. From methylation - four patient groups differing in the degree of malignant cell heterogeneity and clinical outcomes. <details>
    <summary>Paper</summary>
    Patel, Anand G., Orr Ashenberg, Natalie B. Collins, Åsa Segerstolpe, Sizun Jiang, Michal Slyper, Xin Huang, et al. “A Spatial Cell Atlas of Neuroblastoma Reveals Developmental, Epigenetic and Spatial Axis of Tumor Heterogeneity.” Preprint. Cancer Biology, January 7, 2024. https://doi.org/10.1101/2024.01.07.574538.
</details>

- <a name="st-jude-cloud">[St. Jude cloud](https://www.stjude.cloud/)</a> Pediatric cancer resource. Whole genomes, exomes, transcriptomes, free download. Integrates other datasets. 135 subtypes of pediatric cancers, blood cancers, CNS and non-CNS solid tumors. hg38 processed data. [Genomics platform](https://platform.stjude.cloud/) for controlled access. [PeCan](https://pecan.stjude.cloud/) - exploration of somatic variants. [Visualization Community](https://viz.stjude.cloud/) - integrated visualization of multi-omics and clinical information. [ProteinPaint and Genome Paint](https://genomepaint.stjude.cloud/). [Data download](https://platform.stjude.cloud/data/diseases). <details>
    <summary>Paper</summary>
    McLeod, Clay, Alexander M Gout, Xin Zhou, Andrew Thrasher, Delaram Rahbarinia, Samuel Warren Brady, Michael Macias, et al. “St. Jude Cloud: A Pediatric Cancer Genomic Data-Sharing Ecosystem.” Cancer Discovery 11, no. 5 (2021): 1082–99. https://doi.org/10.1158/2159-8290.CD-20-1230.
</details>

- <a name="pedcbioportal">[PedcBioPortal](https://pedcbioportal.kidsfirstdrc.org/)</a> - childhood cancer genomics portal. 261 pediatric PDX models, 37 pediatric malignancies, CNS and rhabdoid tumors, extracranial solid tumors, hematological malignancies. WES (includes segmentation, copy number estimates, high breakpoint density), RNA-seq. Description of individual tumor types. hg19-mm10 alignment. Raw data: https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001437.v1.p1, Processed data: https://figshare.com/projects/Genomic_landscape_of_childhood_cancer_patient-derived_xenograft_models/38147, Code at https://github.com/marislab, Online [cBioPortal](#cbioportal) interface: https://pedcbioportal.kidsfirstdrc.org/. <details>
    <summary>Paper</summary>
    Rokita, Jo Lynne, Komal S. Rathi, Maria F. Cardenas, Kristen A. Upton, Joy Jayaseelan, Katherine L. Cross, Jacob Pfeil, et al. “Genomic Profiling of Childhood Tumor Patient-Derived Xenograft Models to Enable Rational Clinical Trial Design.” Cell Reports 29, no. 6 (November 2019): 1675-1689.e9. https://doi.org/10.1016/j.celrep.2019.09.071.
</details>

- <a name="treehouse">[Treehouse](https://treehousegenomics.ucsc.edu/)</a> - the Treehouse Childhood Cancer Initiative, a pediatric cancer-focused project at the University of California Santa Cruz Genomics Institute. Gene expression (counts, log2 TPM), deidentified clinical data. Compiles data from TCGA, TARGET, ICGC, St. Jude and other consortia, over 12K samples. Data curation challenges. <details>
    <summary>Paper</summary>
    Learned, Katrina, Ann Durbin, Robert Currie, Ellen Towle Kephart, Holly C. Beale, Lauren M. Sanders, Jacob Pfeil, et al. “Barriers to Accessing Public Cancer Genomic Data.” Scientific Data 6, no. 1 (December 2019): 98. https://doi.org/10.1038/s41597-019-0096-4.
</details>

- <a name="ccrr">[The Childhood Cancer Research Resources (CCRR) Portal](https://resources.alexslemonade.org/)</a> maintained by [Alex’s Lemonade Stand Foundation for Childhood Cancer](https://www.alexslemonade.org/). Projects as of September 2021: "Epigenomic profiling of neuroblastoma cell lines", "ATAC-Seq of neuroblastoma cell lines", "MYCN and MYC ChIP-Seq profiling in neuroblastoma cell lines", "Histone ChIP-Seq of neuroblastoma cell lines", "Transcriptomic Profiling of 39 Neuroblastoma Cell Lines", "A novel and highly effective mitochondrial uncoupling drug (MB1-47) in T-cell acute lymphoblastic leukemia", "A Tumor Suppressor Enhancer of PTEN in T-cell development and leukemia", "scRNAseq in Pten enhancer wild-type or deleted thymocytes, enriched for immature thymocyte stages (CD4-CD3-)", "ATAC-seq in NOTCH1-induced mouse T-ALLs", "Temporal, spatial, and genetic constraints contribute to the patterning and penetrance of murine Neurofibromatosis-1 optic glioma", "The Genomic Landscape of Juvenile Myelomonocytic Leukemia", "Mapping the Cellular Origin and Early Evolution of Leukemia in Down Syndrome"

- TARGET pediatric tumors RNA-sequencing dataset: https://ocg.cancer.gov/programs/target/data-matrix

### BRCA data

- <a name="estrogene2">[EstroGene](https://estrogeneii.web.app/)</a> 2.0 database of estrogen-regulated genes, estrogen resistance, interactome. Gene expression (RNA-seq, microarray, from GEO), ChIP-seq, ER Rapid Immunoprecipitation Mass spectrometry of Endogenous protein (RIME) profiling data. Cell lines (23 BRCA, 4 normal, 1 endometrial), under drug treatments (SERM, SERD), and with ESR1 mutations. [Supplementary data](https://www.nature.com/articles/s41523-024-00709-4#Sec20), Data2 - gene signatures under various conditions; Data3 - RIME data. <details>
    <summary>Paper</summary>
    Li, Zheqi, Fangyuan Chen, Li Chen, et al. “The EstroGene2.0 Database for Endocrine Therapy Response and Resistance in Breast Cancer.” npj Breast Cancer 10, no. 1 (2024): 106. https://doi.org/10.1038/s41523-024-00709-4.
</details>

- CTCF ChIP-seq data (Supplementary Table S5). <details>
    <summary>Paper</summary>
    Jacob, Divya R., Wilfried M. Guiblet, Hulkar Mamayusupova, et al. “Nucleosome Reorganisation in Breast Cancer Tissues.” Clinical Epigenetics 16, no. 1 (2024): 50. https://doi.org/10.1186/s13148-024-01656-4.
</details> <details>
    <summary>Data</summary>
  - Normal, MCF10A ([GSE98551](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98551), [GSM4158368](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4158368), [GSM4158370](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4158370)), HMEC ([GSM1022631](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1022631), [GSM749753](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM749753))
  - Cancer, MCF-7 ([GSE130852](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130852), [GSM2257816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2257816), [GSM2067524](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2067524), [GSM2067525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2067525), [GSM822305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM822305)), T47D ([GSM3045107](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3045107), [GSM3045110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3045110), [GSM3415545](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3415545), [GSM5098085](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5098085))
</details>

- [Annotated Compendium of 102 Breast Cancer Gene-Expression Datasets](https://osf.io/eky3p/) - Uniformly processed microarray and bulk RNA-seq breast cancer data from GEO, ArrayExpress, [METABRIC](#metabric), selected datasets from [MetaGxData](#metagxdata), curatedBreastData, ICGC, TCGA. Manually curated metadata, mapped to NCIT standardized terms. 17,151 patients. Dockerized scripts to recreate the data. <details>
    <summary>Paper</summary>
    Nwosu, Ifeanyichukwu O., Daniel D. Tabler, Greg Chipman, and Stephen R. Piccolo. “Annotated Compendium of 102 Breast Cancer Gene-Expression Datasets.” Preprint. Genomics, September 24, 2023. https://doi.org/10.1101/2023.09.22.559045.
</details>

- <a name="estrogene">[Estrogene.org](https://estrogene.org/)</a> - database of estrogen receptor regulome (gene expression, ChIP-seq) in breast cancer (246 experiments), uniformly processed, batch effect regressed. Early and late estrogen activation programs differ. Early response includes ER cofactors and chromatin-associated factors (CTCF, RAD21, STAG1). Discovery of bidirectionally regulated genes. Supplementary Table S8 - High-confidence E2-regulated genes and BETA score; Table S10, S11 - gene signatures for early/mid/late ER response, genes specific to MCF7 or T47D, monodirectional and bidirectional genes. <details>
    <summary>Paper</summary>
    Li, Zheqi, Tianqin Li, Megan E. Yates, Yang Wu, Amanda Ferber, Lyuqin Chen, Daniel D. Brown, et al. “The EstroGene Database Reveals Diverse Temporal, Context-Dependent, and Bidirectional Estrogen Receptor Regulomes in Breast Cancer.” Cancer Research 83, no. 16 (August 15, 2023): 2656–74. https://doi.org/10.1158/0008-5472.CAN-23-0539.
</details>

- ERα-associated translocations underlie oncogene amplifications in breast cancer. Oncogene amplifications in breast cancer are formed by translocation-bridge (TB) amplification, facilitated by estrogen (but associated with reduced ER transcriptome activity). Intro into the mechanisms of oncogene amplifications (focal in nature, double-stranded breaks through the breakage-fusion-bridge cycle, chromothripsis). Analysis of 780 WGS data from 5 published studies. Inter-chromosomal translocations frequently precede focal amplifications. Pan-cancer analysis, four groups of translocation types. [PCAWG data](https://docs.icgc.org/pcawg/data/) - multi-omics data for multiple cancers. [Supplementary Table 2](https://www.nature.com/articles/s41586-023-06057-w#Sec29) - Focally amplified segments and their boundary structural variations in 780 breast cancers (integrated CNV and SV), hg19 coordinates. [Hartwig Medical Foundation tools](https://github.com/hartwigmedical/hmftools) - WGS processing pipeline. Somatic variant calls, including SNVs, indels, SVs and allelic copy-number information for 780 breast cancer cases at [the Park Laboratory](http://compbio.med.harvard.edu/TBAmplification/), [GitHub](https://github.com/parklab/focal-amplification). <details>
    <summary>Paper</summary>
    Lee, Jake June-Koo, Youngsook Lucy Jung, Taek-Chin Cheong, Jose Espejo Valle-Inclan, Chong Chu, Doga C. Gulhan, Viktor Ljungström, et al. “ERα-Associated Translocations Underlie Oncogene Amplifications in Breast Cancer.” Nature 618, no. 7967 (2023): 1024–32. https://doi.org/10.1038/s41586-023-06057-w.
</details>

- <a name="bclncrdb">[BCLncRDB](http://sls.uohyd.ac.in/new/bclncrdb/)</a> - database of breast cancer-associated lncRNAs. 5,279 entries, including (I) Differentially expressed and methylated lncRNAs, (II) Stage and subtype-specific lncRNAs, and (III) Drugs, Subcellular localization, Sequence, and Chromosome information. Compared with non-BRCA-specific Lnc2cancer, LncRNADisease, LnCaNet, Lnc2catlas. Reprocessed data from GEO (GSE60689, GSE64790, GSE113851, and GSE119233), LncLocator, TCGA, literature. [Download](http://sls.uohyd.ac.in/new/bclncrdb/Downloads.php) Excel files. Note: the journal version of the paper (Functional & Integrative Genomics, 2023) was retracted in 2024. <details>
    <summary>Paper</summary>
    Kumar, Swapnil, Avantika Agarwal, and Vaibhav Vindal. “BCLncRDB: A Comprehensive Database of LncRNAs Associated with Breast Cancer.” Preprint. Bioinformatics, December 8, 2022. https://doi.org/10.1101/2022.12.05.519223.

    Kumar, Swapnil, Avantika Agrawal, and Vaibhav Vindal. “Retraction Note: BCLncRDB: A Comprehensive Database of LncRNAs Associated with Breast Cancer.” Functional & Integrative Genomics 24, no. 3 (2024): 97. https://doi.org/10.1007/s10142-024-01372-5.
</details>

- TNBC subtyping and multi-omics characterization for therapeutic vulnerabilities. TCGA, CPTAC, [METABRIC](#metabric), MET500 data. [TNBCtype](https://cbc.app.vumc.org/tnbc/), two basal-like (BL1, BL2), mesenchymal (M), and luminal androgen receptor (LAR) subtypes. Mutation, copy number, transcriptomic, epigenetic, proteomic (RPPA), and phospho-proteomic data. Deconvolution of bulk RNA-seq using epithelial and immune scRNA-seq signatures ([MuSic](https://xuranw.github.io/MuSiC/articles/MuSiC.html), [xCell](https://comphealth.ucsf.edu/app/xcell)). [DepMap](#depmap), Genomics of Drug Sensitivity in Cancer ([GDSC](#cancerrxgene)), PDXs for defining and validating targets. Tumors with mixed subtypes have decreased overall survival, potentially due to transition between states. Mesenchymal subtype characterized by absence of immune cells, low PD-L1 expression, decreased methylation, repression of antigen-presentation genes by PRC2 complex that can be reversed by PRC2 inhibitors. [Data references](https://www.nature.com/articles/s41467-021-26502-6#data-availability), including [Breast Cancer PDTX Encyclopaedia](#bcape) - A Biobank of Breast Cancer Explants with Preserved Intra-tumor Heterogeneity to Screen Anticancer Compounds. [GitHub](https://github.com/TransBioInfoLab/TNBC_analysis) with scripts to download and analyze all data. [Supplementary data](https://www.nature.com/articles/s41467-021-26502-6#Sec49) for TCGA, CPTAC, METABRIC, MET500 samples, separate for each [TNBCtype](#tnbctype) subtype, [description](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-021-26502-6/MediaObjects/41467_2021_26502_MOESM3_ESM.pdf). Supplementary Data 1 - Subtype annotation, ER, PR and HER2 calls; Supplementary Data 2 - TNBCsubtype clinical information and cell type, mutational, immune signatures; Supplementary Data 3 - GSVA KEGG/Hallmark/Reactome pathway analysis; Supplementary Data 4 - TNBC subtype mutation and GISTIC copy number (coordinates of amplifications/deletions) analysis; Supplementary Data 5 - TNBC subtype-specific significant differentially expressed genes, methylation, RPPA, CPTAC protein and phosphoprotein results; Supplementary Data 6 - Cell line subtyping and genetic and pharmacological dependencies from DepMap, GDSC, and PDTX models; Supplementary Data 7 - DNA methylation and ELMER analysis. <details>
    <summary>Paper</summary>
    Lehmann, Brian D., Antonio Colaprico, Tiago C. Silva, Jianjiao Chen, Hanbing An, Yuguang Ban, Hanchen Huang, et al. “Multi-Omics Analysis Identifies Therapeutic Vulnerabilities in Triple-Negative Breast Cancer Subtypes.” Nature Communications 12, no. 1 (November 1, 2021): 6276. https://doi.org/10.1038/s41467-021-26502-6.
</details>

- A single-cell and spatially resolved atlas of human breast cancers. [SCSubtype](https://github.com/Swarbricklab-code/BrCa_cell_atlas) - intrinsic cell type subtyping for scRNA-seq data, to classify intratumor heterogeneity (ITTH) and derive seven gene modules (GMs), each containing 200 genes. Tested against PAM50 classification, pseudobulk method. Applied to 11 ER+, 5 HER2+ and 10 TNBC breast primary tumors, over 130K cells, integrated using Seurat's anchoring method. inferCNV to separate normal/cancer cells. Immunophenotyping (CITE-seq), detailed immune milieu of breast cancer (lymphocytes and innate lymphoid cells, myeloid, stromal subclasses). Spatial transcriptomics to resolve heterogeneity. Nine clusters with unique cellular compositions and clinical outcomes. [Supplementary information](https://www.nature.com/articles/s41588-021-00911-1#Sec39). Supplementary Table 4 - gene lists for each scSubtype (Basal_SC, Her2E_SC, LumA_SC and LumB_SC). Supplementary Table 5 - gene lists for the 7 ITTH gene-modules (GM1-7). Processed [data](https://singlecell.broadinstitute.org/single_cell/study/SCP1039/a-single-cell-and-spatially-resolved-atlas-of-human-breast-cancers) on the Broad Institute Single Cell portal (text format), [GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078). Raw data at [EGAS00001005173](https://ega-archive.org/studies/EGAS00001005173). Spatial transcriptomics data at [Zenodo](https://zenodo.org/record/4739739). <details>
    <summary>Paper</summary>
    Wu, Sunny Z., Ghamdan Al-Eryani, Daniel Lee Roden, Simon Junankar, Kate Harvey, Alma Andersson, Aatish Thennavan, et al. “A Single-Cell and Spatially Resolved Atlas of Human Breast Cancers.” Nature Genetics 53, no. 9 (September 2021): 1334–47. https://doi.org/10.1038/s41588-021-00911-1.
</details>

- Super-enhancer characterization in TNBC, integrative analysis of transcriptomics and ChIP-seq (H3K27ac, H3K4me1, H3K4me3). Super-enhancers are defined by size (ChromHMM-detected using H3K27ac, inflection point on the size distribution curve), can be used to define cell types. Defining TNBC-specific and non-specific SEs. Target genes using ARACNE. Experimentally validated FOXC1, MET, ANLN genes. [GitHub](https://github.com/CityUHK-CompBio/TNBCSE_code). [Supplementary Data 2](https://www.nature.com/articles/s41467-021-22445-0#Sec34) - TNBC-specific super-enhancers and predicted target genes, [hg19 BED](data/TNBC_superenhancers_Huang_2021_hg19.bed), [hg38 BED](data/TNBC_superenhancers_Huang_2021_hg38.bed) <details>
    <summary>Paper</summary>
    Huang, Hao, Jianyang Hu, Alishba Maryam, Qinghua Huang, Yuchen Zhang, Saravanan Ramakrishnan, Jingyu Li, et al. “Defining Super-Enhancer Landscape in Triple-Negative Breast Cancer by Multiomic Profiling.” Nature Communications 12, no. 1 (April 14, 2021): 2242. https://doi.org/10.1038/s41467-021-22445-0.
</details>

- BRCA GWAS identifies 32 novel susceptibility loci. 133,384 breast cancer cases and 113,789 controls, plus 18,908 BRCA1 mutation carriers (9,414 with breast cancer) of European ancestry, using both standard and novel methodologies that account for underlying tumor heterogeneity by estrogen receptor, progesterone receptor and human epidermal growth factor receptor 2 status and tumor grade. [INQUISIT](https://github.com/jmbeesley/inquisit_for_bc_screen)  (Integrated eQTL and In Silico Prediction of GWAS Targets) to intersect candidate causal variants (CCVs) with functional annotation data from public databases to identify potential target genes. [Scripts](https://github.com/andrewhaoyu/breast_cancer_data_analysis), [TOP](https://github.com/andrewhaoyu/TOP) - R package for Two-stage polytomous logistic regression. [Summary statistics](https://bcac.ccge.medschl.cam.ac.uk/bcacdata/) at the Breast Cancer Association Consortium (BCAC) and at [CIMBA](https://cimba.ccge.medschl.cam.ac.uk/projects/) – Consortium of Investigators of Modifiers of BRCA1/2. [Supplementary information](https://www.nature.com/articles/s41588-020-0609-2#Sec20) Table S5-S14 - variants identified by different methods in different conditions. Supplementary Table 15: INQUISIT analysis results, linking coordinates of variants with genes. <details>
    <summary>Paper</summary>
    Zhang, Haoyu, Thomas U. Ahearn, Julie Lecarpentier, et al. “Genome-Wide Association Study Identifies 32 Novel Breast Cancer Susceptibility Loci from Overall and Subtype-Specific Analyses.” Nature Genetics 52, no. 6 (2020): 572–81. https://doi.org/10.1038/s41588-020-0609-2.
</details>

- <a name="breast-cancer-landscape">[BREAST CANCER LANDSCAPE RESOURCE](http://www.breastcancerlandscape.org/)</a> - A web portal to proteomics, transcriptomics, genomics and metabolomics of breast cancer. Proteogenomics of breast cancer subtypes. \~10K proteins by LC-MS/MS. 9 samples for each of the five PAM50 subtypes. Protein expression partially recapitulates PAM50 subtypes, their own consensus clustering. High correlation with mRNA, less so for CNV. Correlation of 290 proteins that are FDA-approved drug targets. [Online tool](http://www.breastcancerlandscape.org/), [Supplementary Data 1](https://www.nature.com/articles/s41467-019-09018-y#Sec15) has the full protein expression matrix. <details>
    <summary>Paper</summary>
    Johansson, Henrik J., Fabio Socciarelli, Nathaniel M. Vacanti, et al. “Breast Cancer Quantitative Proteome and Proteogenomic Landscape.” Nature Communications 10, no. 1 (December 2019): 1600. https://doi.org/10.1038/s41467-019-09018-y.
</details>

- ERalpha ChIP-seq data from six female BRCA patients, [GSE104399](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104399) <details>
    <summary>Paper</summary>
    Severson, Tesa M., Yongsoo Kim, Stacey E. P. Joosten, et al. “Characterizing Steroid Hormone Receptor Chromatin Binding Landscapes in Male and Female Breast Cancer.” Nature Communications 9, no. 1 (2018): 482. https://doi.org/10.1038/s41467-018-02856-2.
</details>

- BRCA GWAS in 122,977 European cases and 105,974 controls and 14,068 Asian cases and 13,104 controls. 65 new loci that are associated with overall breast cancer risk at p<5E-8. <details>
    <summary>Paper</summary>
    Michailidou, Kyriaki, Sara Lindström, Joe Dennis, et al. “Association Analysis Identifies 65 New Breast Cancer Risk Loci.” Nature 551, no. 7678 (November 2017): 92–94. https://doi.org/10.1038/nature24284.
</details> <details>
    <summary>Supplementary material</summary>
    https://www.nature.com/articles/nature24284#Sec23  
    - **Supplementary information** - Supplementary Tables 1, 2 and 24, Supplementary Table Guide.  
        - **Supplementary Table 2** - Associations between previously reported breast cancer associated SNPs and breast cancer risk in the combined analysis of GWAS + iCOGS + OncoArray data for overall breast cancer. SNP rsIDs and genes.  
        - **Supplementary Table 23** - BRCA SNPs, genes, categorized by pathways.  
        - **Supplementary Table 24** - Pathway enrichment results and references.  
    - **Supplementary data** - Supplementary Tables 3–5, 7, 9–12, 14–17, 21–23 and 25–33.  
        - **Supplementary Tables 4-6** - SNP associations with ER+, ER-, Asian BRCA.  
        - **Supplementary Table 7** - List of 65 breast cancer loci, with the number of credible risk variants and browser links.  
    - **Supplementary Table 6** - 65 newly identified susceptibility loci for overall breast cancer. rsID, hg19 coordinates, genes.  
    - **Supplementary Table 8** - Summary statistics for all variants for which the association with overall breast cancer in the combined dataset was significant at P<0.00001. SNPs, coordinates, p-values.  
    - **Supplementary Table 13** - 2,221 credible variants at 65 novel loci, with genomic annotations, UCSC Genome Browser links.  
    - **Supplementary Table 18** - gene-SNP eQTL associations significant at P<0.05 in the TCGA and METABRIC datasets.  
    - **Supplementary Table 19/20** - Summary/Detailed INQUISIT gene prediction scores, separated to distal, promoter, coding, detected with OncoArray and published data.  
</details>

- Pooled shRNA screen of 77 breast cancer cell lines. siMEM algorithm to improve identification of susceptibility/driver genes. Known and novel genes. [Processed gene expression and proteomics data](http://neellab.github.io/bfg/), [Supplementary data](https://www.cell.com/cell/fulltext/S0092-8674(15)01624-4#supplementaryMaterial) with BRCA genes: [Table S2](data/Marcotte_2016_BRCA/Marcotte_2016_BRCA_mmc3.xls) - BRCA general essential and HER2+ specific genes; [Table S3](data/Marcotte_2016_BRCA/Marcotte_2016_BRCA_mmc4.xls) - subtype-specific essential genes; [Table S4](data/Marcotte_2016_BRCA/Marcotte_2016_BRCA_mmc5.xls) - Genes Synthetic Lethal with Specific CNAs, MYCN-interacting genes; [Table S5](data/Marcotte_2016_BRCA/Marcotte_2016_BRCA_mmc6.xls) - Genes Associated with Functional Clusters and Drug Response; [Table S6](data/Marcotte_2016_BRCA/Marcotte_2016_BRCA_mmc7.xls) - Genes Associated with Expression or Copy Number Loss. <details>
    <summary>Paper</summary>
    Marcotte, Richard, Azin Sayad, Kevin R. Brown, Felix Sanchez-Garcia, Jüri Reimand, Maliha Haider, Carl Virtanen, et al. “Functional Genomic Landscape of Human Breast Cancer Drivers, Vulnerabilities, and Resistance.” Cell 164, no. 1–2 (2016): 293–309. https://doi.org/10.1016/j.cell.2015.11.062.
</details>

- <a name="metabric">[METABRIC paper](https://www.nature.com/articles/nature10983)</a>. CNV/SNP and gene expression discovery and validation in 997 and 995 primary breast tumors, PAM50-classified. CNA segmentation using Circular Binary Segmentation (CBS). Integrative k-means clustering using 1000 genes cis-associated with CNVs, 10 clusters, characteristics of each. Affy/Illumina microarrays. Coordinates in hg18. [Supplementary tables](https://www.nature.com/articles/nature10983#Sec10): Tables S2, S3 - clinical annotations; Tables S5, S12 - gene-centric Minimal common regions of alteration for CNAs (derived from CBS), stratified by ER status and PAM50 subtype for regions with frequency > 0.05; Tables S22, S23 - region-centric amplifications, S24 - deletions. [Data on cBioPortal](https://www.cbioportal.org/study/summary?id=brca_metabric), including targeted sequencing of 2509 primary breast tumors with 548 matched normals (Pereira 2016). <details>
    <summary>Paper</summary>
    Curtis, Christina, Sohrab P. Shah, Suet-Feung Chin, et al. “The Genomic and Transcriptomic Architecture of 2,000 Breast Tumours Reveals Novel Subgroups.” Nature 486, no. 7403 (June 2012): 346–52. https://doi.org/10.1038/nature10983.

    Pereira, Bernard, Suet-Feung Chin, Oscar M. Rueda, et al. “The Somatic Mutation Profiles of 2,433 Breast Cancers Refine Their Genomic and Transcriptomic Landscapes.” Nature Communications 7, no. 1 (2016): 11479. https://doi.org/10.1038/ncomms11479.
</details>

- LINCS, Breast Cancer Profiling Project, Gene Expression 1: Baseline mRNA sequencing on 35 breast cell lines, downloadable matrix of RPKM values. http://lincs.hms.harvard.edu/db/datasets/20348/main

## PDX

- <a name="xenocomm">[XenoComm](https://github.com/bwalker1/xenocomm)</a> - cross-species ligand-receptor interaction. A three-stage probabilistic model learned via variational inference. Data split into human and mouse. Infers separate human and mouse accessibility variables, Gamma distribution. Receptor expression is modeled using lognormal. Ligand-receptor database from NicheNet and the Garcia-Alonso transcription factor resource (DoRothEA). The cross-species enrichment score measures the marginal increase in predicted receptor activation after adding human-derived ligands over the baseline of only mouse-derived ligand expression. Single-species analogs: CellChat, NicheNet, CellPhoneDB, COMMOT (spatial). Python, TensorFlow. <details>
    <summary>Paper</summary>
    Walker, Benjamin L., Linh M. Vuong, Jessica Shiu, et al. “Identifying Cross-Species Communication with XenoComm.” Genome Biology, December 4, 2026. https://doi.org/10.1186/s13059-026-04381-8.
</details>

- Tumor-derived organoid biobank from the UK (Wellcome Sanger Institute), part of the Human Cancer Models Initiative (HCMI). 256 clinically annotated tumor organoids, colorectal, oesophageal, ovarian, pancreatic and gastric cancers. Whole-genome (copy number, mutational signatures (SigProfilerExtractor), chromothripsis (ShatterSeek), homologous recombination (CHORD)) and transcriptome sequencing, and genome-wide CRISPR–Cas9 screens across 162 organoids ([BAGEL2](#bagel2) method). https://cellmodelpassports.sanger.ac.uk/, https://dataminer.depmap.sanger.ac.uk/. Tools: SNV and indel calling, https://github.com/cancerit (CaVEMan, cgpPindel, cgpCaVEManPostProcessing, vafCorrect); Structural variants and copy number, https://github.com/hartwigmedical/hmftools (AMBER, COBALT, SAGE, GRIPSS, [PURPLE](#purple)), [GRIDSS2](https://github.com/papenfusslab/gridss) the Genomic Rearrangement IDentification Software Suite, [SigProfilerExtractor](https://github.com/SigProfilerSuite/SigProfilerExtractor) de novo extraction of mutational signatures from data generated in a matrix format, [SigprofilerAssignment](https://github.com/SigProfilerSuite/SigprofilerAssignment); [CHORD](https://github.com/UMCUGenetics/CHORD) homologous recombination, [ShatterSeek](https://github.com/parklab/ShatterSeek) chromothripsis, ADaM [CoRe](https://github.com/DepMap-Analytics/CoRe) fitness genes. Full CRISPR analysis R pipeline [SangerOrganoidBiobank](https://github.com/Garnett-Lab/SangerOrganoidBiobank). <details>
    <summary>Paper</summary>
    Herranz-Ors, C., S. G. Bhosle, A. E. Beck, et al. “A Tumour-Derived Organoid Biobank Maps Cancer Gene Dependencies.” Nature 657, no. 8132 (2026): 765–74. https://doi.org/10.1038/s41586-026-10830-y.
</details>

- The Human Cancer Models Initiative ([HCMI](https://appshare.cancer.gov/HCMI_Explorer_Suite/)), 665 models, 25 cancer types, 153 models of rare cancers, 71 models of non-European ancestry. High genetic and epigenetic concordance. Integration and matching with TCGA, TARGET, [DepMap](#depmap). <details>
    <summary>Paper</summary>
    ElHarouni, Dina, Mushriq Al-Jazrawe, Seongmin Choi, et al. “A Compendium of Next-Generation Patient-Derived Models for Diverse Cancers.” Nature 657, no. 8132 (2026): 775–88. https://doi.org/10.1038/s41586-026-10806-y.
</details>

- <a name="xenomake">[Xenomake](https://github.com/qianzhulab/Xenomake)</a> - [Xengsort](#xengsort) wrapper for 10x spatial transcriptomics. Tested on TNBC PDX spatial data. Outperforms Space Ranger aligning to the barnyard genome. <details>
    <summary>Paper</summary>
    Strope, Benjamin S., Katherine E. Pendleton, William Z. Bowie, Gloria V. Echeverria, and Qian Zhu. “Xenomake: A Pipeline for Processing and Sorting Xenograft Reads from Spatial Transcriptomic Experiments.” Bioinformatics 40, no. 11 (2024): btae608. https://doi.org/10.1093/bioinformatics/btae608.
</details>

- <a name="pdxnet-images">**PDXNet Image Repository**</a>, hosted on the Seven Bridges Cancer Genomics Cloud [CGC](https://www.cancergenomicscloud.org/) - pan-cancer repository of nearly 1000 PDX and paired human progenitor H&E images, associated with genomic and transcriptomic data, clinical metadata, pathological annotations. <details>
    <summary>Paper</summary>
    White, Brian S., Xing Yi Woo, Soner Koc, et al. “A Pan-Cancer Patient-Derived Xenograft Histology Image Repository with Genomic and Pathologic Annotations Enables Deep Learning Analysis.” Cancer Research 84, no. 13 (2024): 2060–72. https://doi.org/10.1158/0008-5472.CAN-23-1349.
</details>

- Catalogs of PDX models: [CancerModels](https://www.cancermodels.org/), [PDXfinder](https://www.pdxfinder.org/), [EurOPDX](https://www.europdx.eu/), [PRoXe](https://www.proxe.org/), [PDMR](https://pdmr.cancer.gov/) - Patient-derived Models Repository, [BCM PDX portal](https://pdxportal.research.bcm.edu/pdxportal/), [Jackson Laboratory PDX models](https://www.jax.org/jax-mice-and-services/in-vivo-pharmacology/oncology-services/pdx-tumors). <details>
    <summary>Paper</summary>
    Perova, Zinaida, Mauricio Martinez, Tushar Mandloi, et al. “PDCM Finder: An Open Global Research Platform for Patient-Derived Cancer Models.” Nucleic Acids Research 51, no. D1 (2023): D1360–66. https://doi.org/10.1093/nar/gkac1021.

    Conte, Nathalie, Jeremy C. Mason, Csaba Halmagyi, et al. “PDX Finder: A Portal for Patient-Derived Tumor Xenograft Model Discovery.” Nucleic Acids Research 47, no. D1 (2019): D1073–79. https://doi.org/10.1093/nar/gky984.
</details>

- <a name="pdxnet-portal">[PDXnet portal](https://portal.pdxnetwork.org/)</a> - PDX models, data, workflow and discovery tools. The PDXNet Portal provides a way for researchers to learn about the PDX models, sequencing data (DNA and RNA), and PDX Minimum Information metadata tools generated by the network for public use. [PDXnetwork](https://www.pdxnetwork.org/) funding opportunity. <details>
    <summary>Paper</summary>
    Koc, Soner, Michael W Lloyd, Jeffrey W Grover, Nan Xiao, Sara Seepo, Sai Lakshmi Subramanian, Manisha Ray, et al. “PDXNet Portal: Patient-Derived Xenograft Model, Data, Workflow and Tool Discovery.” NAR Cancer 4, no. 2 (April 8, 2022): zcac014. https://doi.org/10.1093/narcan/zcac014.
</details>

- Genomic characterization (WES: mutation, copy number, RNA-seq: fusion, transcriptomic profiles, and NCI-MATCH arms) of 536 PDX models across 25 cancer types. Mutations may disappear in PDXs. Multi-tool genomic variant calling ([somaticwrapper](https://github.com/ding-lab/somaticwrapper), [somatic.Mutect2_tumorOnly](https://github.com/ding-lab/PDX-PanCanAtlas/tree/master/data_process/somatic.Mutect2_tumorOnly), [germlinewrapper](https://github.com/ding-lab/germlinewrapper), [CharGer](https://github.com/ding-lab/CharGer), [hatchet](#hatchet), [msisensor2](https://github.com/niu-lab/msisensor2), all scripts on [GitHub](https://github.com/ding-lab/PDX-PanCanAtlas/tree/master/data_process)).  Somatic mutations, copy number segment-level and gene-level, copy number chromosome arm-level, fusion, and gene expression data in text format at [Figshare](https://doi.org/10.6084/m9.figshare.14390408). Interactive viewer at [PDX Variant Viewer at WUSTL](https://pdx.wustl.edu/pdx/). <details>
    <summary>Paper</summary>
    Sun, Hua, Song Cao, R. Jay Mashl, Chia-Kuei Mo, Simone Zaccaria, Michael C. Wendl, Sherri R. Davies, et al. “Comprehensive Characterization of 536 Patient-Derived Xenograft Models Prioritizes Candidates for Targeted Treatment.” Nature Communications 12, no. 1 (December 2021): 5086. https://doi.org/10.1038/s41467-021-25177-3.
</details>

- <a name="xengsort">[Xengsort](https://gitlab.com/genomeinformatics/xengsort)</a> - alignment-free human-mouse read separation tool. Three-way bucketed quotiented Cuckoo hashing. Critique of XenofilteR, Xenosplit, Bamcmp and [Disambiguate](#disambiguate), BBsplit, xenome. Outperforms all, 3-4x faster. Python. <details>
    <summary>Paper</summary>
    Zentgraf, Jens, and Sven Rahmann. “Fast Lightweight Accurate Xenograft Sorting.” Algorithms for Molecular Biology 16, no. 1 (December 2021): 2. https://doi.org/10.1186/s13015-021-00181-w.
</details>

- CNA analysis in 1,451 PDX and matched patient tumor (PT) samples from 509 PDX models. PT CNAs strongly conserved through passages. Intro about tumor evolution during engraftment and passaging, previous findings against (Ben-David 2017 reporting CNA divergence) and for CNA fidelity across passages. Five data types (SNPs, WES, WGS, RNA-seq, gene microarray), data agrees with each other except low accuracy for gene expression-based CNAs. PDX CNAs are present but not specifically enriched in cancer-related genes. [PDX WES CNV (Xenome) Tumor-Normal Workflow](https://cgc.sbgenomics.com/public/apps/pdxnet/pdx-wf-commit2/pdx-wes-cnv-xenome-tumor-normal-workflow/) and [WES CNV Tumor-Normal Workflow](https://cgc.sbgenomics.com/public/apps/pdxnet/pdx-wf-commit2/wes-cnv-tumor-normal-workflow/) ran on CGC Seven Bridges. <details>
    <summary>Paper</summary>
    Woo, Xing Yi, Jessica Giordano, Anuj Srivastava, et al. “Conservation of Copy Number Profiles during Engraftment and Passaging of Patient-Derived Cancer Xenografts.” Nature Genetics 53, no. 1 (January 2021): 86–99. https://doi.org/10.1038/s41588-020-00750-6.
</details>

- 37 PDX models from difficult-to-treat breast cancers. Whole-genome, RNA-seq, RPPA. PDXs conserve the molecular landscape and chemosensitivity of their corresponding patient tumors. Correlation of variant allele frequencies with primary tumors was highly variable but overall coding mutations are preserved. [GSE142767](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142767) - RNA-seq data. <details>
    <summary>Paper</summary>
    Savage, Paul, Alain Pacis, Hellen Kuasne, Leah Liu, Daniel Lai, Adrian Wan, Matthew Dankner, et al. “Chemogenomic Profiling of Breast Cancer Patient-Derived Xenografts Reveals Targetable Vulnerabilities for Difficult-to-Treat Tumors.” Communications Biology 3, no. 1 (December 2020): 310. https://doi.org/10.1038/s42003-020-1042-x.
</details>

- <a name="xeva">[Xeva](https://bioconductor.org/packages/Xeva/)</a> (XEnograft Visualization & Analysis) - R/Bioconductor package for processing, visualization and integrative analysis of drug testing in PDX models. Follows the PDX minimum information ([PDX-MI](#pdx-mi)) standards. Handles replicate-based and 1x1x1 experimental design. XevaSet class to store pharmacological response (time vs. tumor volume) and metadata. The 'pdxModel' class to store PDX-MI variables. PDXE XevaSet object containing the Novartis PDX Encyclopedia ([PDXE](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78806)) data (3,470 unique PDX models tested across 57 treatments and derived from 191 patients spanning across 5 different cancer types). Functions to compute the association between genomic features and response to a drug (the slope of curves, angle between the mean control and treatment curves, tumor growth inhibition (TGI), area between the curves, linear mixed model, best average response (BAR), best response (BR), and mRECIST). The 'plotPDX' function displays tumor growth curves, plotting time versus tumor volume data. The 'waterfall' function visualizes population-level response for a given set of PDXs. 'plotmRECIST' displays mRECIST-based drug response as a heatmap, with drugs along heatmap rows and PDXs along columns. Gene expression (major oncomarkers) is consistent across passages. Genes in splicing and posttranscriptional mRNA processing pathways. [Supplementary Data File 2](https://aacrjournals.org/cancerres/article/79/17/4539/638195/Integrative-Pharmacogenomics-Analysis-of-Patient) - Intra-class correlation coefficient (ICC) values for genes across all samples and stratified by tissue type, lower ICC = genes less stably expressed across passages. Supplementary Data File 5 - genomic feature (mutation, CNV, gene expression) associations with drug response, 21 drugs. [Code](https://codeocean.com/capsule/bfb2dd77-53a3-4083-bf3a-16504fc8c786) to reproduce the paper, [GitHub](https://github.com/bhklab/Xeva). <details>
    <summary>Paper</summary>
    Mer, Arvind S., Wail Ba-Alawi, Petr Smirnov, Yi X. Wang, Ben Brew, Janosch Ortmann, Ming-Sound Tsao, David W. Cescon, Anna Goldenberg, and Benjamin Haibe-Kains. “Integrative Pharmacogenomics Analysis of Patient-Derived Xenografts.” Cancer Research 79, no. 17 (September 1, 2019): 4539–50. https://doi.org/10.1158/0008-5472.CAN-19-0349.
</details>

- <a name="pdx-mi">**PDX-MI**</a> - minimal information standards about PDX models (clinical attributes, the process of implantation and passaging, quality assurance, etc., Table 1). <details>
    <summary>Paper</summary>
    Meehan, Terrence F., Nathalie Conte, Theodore Goldstein, Giorgio Inghirami, Mark A. Murakami, Sebastian Brabetz, Zhiping Gu, et al. “PDX-MI: Minimal Information for Patient-Derived Tumor Xenograft Models.” Cancer Research 77, no. 21 (November 1, 2017): e62–66. https://doi.org/10.1158/0008-5472.CAN-17-0582.
</details>

- Oncology Model Fidelity Score based on the Hallmarks of Cancer, an R/Shiny app to check cancer samples from preprocessed or user-supplied gene expression data for the presence of these hallmarks. Quantify fidelity of PDX models in recapitulating human cancers. https://github.com/tedgoldstein/hallmarks <details>
    <summary>Paper</summary>
    Datta, Debajyoti, Theodore Goldstein, Zhiping Gu, and Atul Butte. “Abstract LB-006: Oncology Model Fidelity Scores.” Cancer Research 77, no. 13, Supplement (2017): LB-006. https://doi.org/10.1158/1538-7445.AM2017-LB-006.
</details>

- <a name="disambiguate">[Disambiguate](https://github.com/AstraZeneca-NGS/disambiguate)</a> - human-mouse read separation. Alignment to both genomes separately, selecting best matched genome. Supports multiple aligners, different strategies for STAR/BWA and TopHat/HiSat2. <details>
    <summary>Paper</summary>
    Ahdesmäki, Miika J., Simon R. Gray, Justin H. Johnson, and Zhongwu Lai. “Disambiguate: An Open-Source Application for Disambiguating Two Species in next Generation Sequencing Data from Grafted Samples.” F1000Research 5 (2017): 2741. https://doi.org/10.12688/f1000research.10082.2.
</details>

- <a name="bcape">[BCAPE](https://caldaslab.cruk.cam.ac.uk/bcape/)</a> - a biobank of breast cancer patient-derived tumor xenografts (PDTXs). Diverse molecular subtypes retain intra-tumor heterogeneity. PDTX-derived tumor cells suitable for high-throughput drug screening. 84 models, 20 of which have drug sensitivity data. Model-centric or drug-centric views, gene-centric CNVs, mutations, expression, methylation. All data downloadable on [FigShare](https://figshare.com/articles/dataset/Bruna_et_al_A_biobank_of_breast_cancer_explants_with_preserved_intra-tumor_heterogeneity_to_screen_anticancer_compounds_Cell_2016/2069274). [GitHub](https://github.com/crukci-bioinformatics/BCaPE). <details>
    <summary>Paper</summary>
    Bruna, Alejandra, Oscar M. Rueda, Wendy Greenwood, Ankita Sati Batra, Maurizio Callari, Rajbir Nath Batra, Katherine Pogrebniak, et al. “A Biobank of Breast Cancer Explants with Preserved Intra-Tumor Heterogeneity to Screen Anticancer Compounds.” Cell 167, no. 1 (September 2016): 260-274.e22. https://doi.org/10.1016/j.cell.2016.08.041.
</details>

- 1 x 1 x 1 experimental design (PDX clinical trial or PCT) in vivo compound screens to assess the population responses to 62 treatments across six indications. Multi-omics correlation support compensates for single sample experiments. mRECIST criteria to measure drug response. <details>
    <summary>Paper</summary>
    Gao, Hui, Joshua M. Korn, Stéphane Ferretti, John E. Monahan, Youzhen Wang, Mallika Singh, Chao Zhang, et al. “High-Throughput Screening Using Patient-Derived Tumor Xenografts to Predict Clinical Trial Drug Response.” Nature Medicine 21, no. 11 (November 2015): 1318–25. https://doi.org/10.1038/nm.3954.
</details>

- <a name="smap">[SMAP](https://github.com/cit-bioinfo/SMAP)</a> is a pipeline for processing xenograft sequencing data. It takes FASTQ as input and outputs species-specific BAM or gene counts. https://github.com/cit-bioinfo/SMAP

## Methylation

- <a name="pancan-meqtl">[Pancan-meQTL](http://bioinfo.life.hust.edu.cn/Pancan-meQTL/)</a> database of meQTLs across 23 TCGA cancer types. Cis-, trans-meQTLs, pancancer-meQTLs, survival meQTLs. SNP-, gene-, CpG-centric search for each cancer. Visualization, KM plots for survival. Download. http://bioinfo.life.hust.edu.cn/Pancan-meQTL/. <details>
    <summary>Paper</summary>
    Gong, Jing, Hao Wan, Shufang Mei, Hang Ruan, Zhao Zhang, Chunjie Liu, An-Yuan Guo, Lixia Diao, Xiaoping Miao, and Leng Han. “Pancan-MeQTL: A Database to Systematically Evaluate the Effects of Genetic Variants on Methylation in Human Cancer.” Nucleic Acids Research 47, no. D1 (2019): D1066–72. https://doi.org/10.1093/nar/gky814.
</details>

- <a name="mexpress">[MEXPRESS](http://mexpress.be/)</a> - Gene-centric methylation and correlation with clinical parameters. http://mexpress.be/ <details>
    <summary>Paper</summary>
    Koch, Alexander, Tim De Meyer, Jana Jeschke, and Wim Van Criekinge. “MEXPRESS: Visualizing Expression, DNA Methylation and Clinical TCGA Data.” BMC Genomics 16, no. 1 (2015): 636. https://doi.org/10.1186/s12864-015-1847-z.
</details>

- <a name="wanderer">[Wanderer](http://gattaca.imppc.org:3838/wanderer/index.html)</a> - An interactive viewer to explore DNA methylation and gene expression data in human cancer <details>
    <summary>Paper</summary>
    Díez-Villanueva, Anna, Izaskun Mallona, and Miguel A. Peinado. “Wanderer, an Interactive Viewer to Explore DNA Methylation and Gene Expression Data in Human Cancer.” Epigenetics & Chromatin 8, no. 1 (2015): 22. https://doi.org/10.1186/s13072-015-0014-8.
</details>

## CRISPR

- <a name="bagel2">[BAGEL2](https://github.com/hart-lab/bagel)</a> gene essentiality classifier. Input: a tab-separated plain text file of gRNA read counts (Bowtie 1, [MAGeCK](https://sourceforge.net/p/mageck/wiki/Home/) pipeline, [poolQ](https://portals.broadinstitute.org/gpp/public/software/poolq)). [CRISPRcleanR](https://github.com/francescojm/CRISPRcleanR) for copy number effect correction. <details>
    <summary>Paper</summary>
    Kim, Eiru, and Traver Hart. “Improved Analysis of CRISPR Fitness Screens and Reduced Off-Target Effects with the BAGEL2 Gene Essentiality Classifier.” Genome Medicine 13, no. 1 (2021): 2. https://doi.org/10.1186/s13073-020-00809-3.
</details>

- CRISPR screen analysis guidelines. R implementation of [BAGEL](https://github.com/francescojm/BAGELR) gene essentiality significance, [ADaM](https://github.com/francescojm/ADAM) Adaptive Daisy Model to discriminate core-fitness/context-specific essential genes in large-scale CRISPR-Cas9 screens, [CRISPRcleanR](https://github.com/francescojm/CRISPRcleanR) Unsupervised correction of gene independent cell responses to CRISPR-Cas9. <details>
    <summary>Paper</summary>
    Behan, Fiona M., Francesco Iorio, Gabriele Picco, et al. “Prioritization of Cancer Therapeutic Targets Using CRISPR–Cas9 Screens.” Nature 568, no. 7753 (2019): 511–16. https://doi.org/10.1038/s41586-019-1103-9.
</details>

- <a name="mageck">[MAGeCK](https://bitbucket.org/liulab/mageck/src/master/)</a> - Model-based Analysis of Genome-wide CRISPR/Cas9 Knockout, for prioritizing sgRNAs, genes and positively and negatively selected pathways ranked by RRA. Benchmarked against RNAi Gene Enrichment Ranking (RIGER), Redundant siRNA Activity (RSA), edgeR/DESeq. [Wiki](https://sourceforge.net/p/mageck/wiki/Home/), [GitHub](https://github.com/liulab-dfci/MAGeCK) with links. <details>
    <summary>Paper</summary>
    Li, Wei, Han Xu, Tengfei Xiao, et al. “MAGeCK Enables Robust Identification of Essential Genes from Genome-Scale CRISPR/Cas9 Knockout Screens.” Genome Biology 15, no. 12 (2014): 554. https://doi.org/10.1186/s13059-014-0554-4.
</details>

## Misc

- <a name="mantis">[MANTIS](https://github.com/OSU-SRLab/MANTIS)</a> - Microsatellite Analysis for Normal-Tumor InStability <details>
    <summary>Paper</summary>
    Kautto, Esko A., Russell Bonneville, Jharna Miya, et al. “Performance Evaluation for Rapid Detection of Pan-Cancer Microsatellite Instability with MANTIS.” Oncotarget 8, no. 5 (2017): 7452–63. https://doi.org/10.18632/oncotarget.13918.
</details>

- <a name="msiseq">[MSIseq](https://CRAN.R-project.org/package=MSIseq)</a> - R package for microsatellite instability detection from exome mutation data (30X depth is OK). MSI is a form of hypermutation that occurs in some tumors due to defects in cellular DNA mismatch repair. MSI is characterized by frequent somatic mutations (i.e., cancer-specific mutations) that change the length of simple repeats (e.g., AAAAA...., GATAGATAGATA...) in tumor and matched normal DNA. Similar tools MSIsensor and mSINGS. Tested four classifiers (logistic regression, decision tree, random forest, naive Bayes from RWeka) on 10 variables (derived from the number of mutations). <details>
    <summary>Paper</summary>
    Ni Huang, Mi, John R. McPherson, Ioana Cutcutache, Bin Tean Teh, Patrick Tan, and Steven G. Rozen. “MSIseq: Software for Assessing Microsatellite Instability from Catalogs of Somatic Mutations.” Scientific Reports 5, no. 1 (October 2015): 13321. https://doi.org/10.1038/srep13321.
</details>
