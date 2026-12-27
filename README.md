# **Analisi dell'espressione genica nel carcinoma mammario**
**Analisi RNA-seq dei dati TCGA-BRCA mediante R e DESeq2**

Progetto personale di bioinformatica dedicato all'analisi dell'espressione genica nel carcinoma mammario, basato sui dati pubblici del progetto The Cancer Genome Atlas (TCGA-BRCA).

L'obiettivo è confrontare i profili di espressione genica tra tessuti tumorali e tessuti mammari normali, utilizzando strumenti di analisi statistica e visualizzazione dei dati biologici.

## **2. Obiettivo biologico**
L'obiettivo biologico del progetto è identificare le differenze nell'espressione genica tra tessuti mammari tumorali e tessuti mammari normali.

Attraverso l'analisi dei dati RNA-seq si intende individuare i geni che presentano variazioni significative di espressione e valutare la capacità di distinguere i due gruppi di campioni.

L'analisi mira inoltre a esplorare i possibili processi biologici associati alle differenze osservate.

## **3. Dataset TCGA-BRCA**
I dati utilizzati provengono dal progetto TCGA-BRCA (The Cancer Genome Atlas - Breast Invasive Carcinoma), accessibile attraverso il portale Genomic Data Commons (GDC).

Sono stati selezionati dati di espressione genica RNA-seq ottenuti mediante il workflow STAR - Counts.

L'analisi finale comprende 226 campioni:

- 113 campioni di tessuto mammario normale (Solid Tissue Normal).

- 113 campioni di tessuto tumorale primario (Primary Tumor).

I campioni sono organizzati in 113 coppie appartenenti agli stessi pazienti, consentendo un confronto appaiato tra tessuto tumorale e normale.
## 
## **4. Metodologia e strumenti utilizzati**
L'analisi è stata condotta utilizzando il linguaggio di programmazione **R** e l'ambiente di sviluppo **RStudio**.

I dati RNA-seq sono stati scaricati dal portale **Genomic Data Commons (GDC)**, selezionando il progetto TCGA-BRCA e i campioni di carcinoma mammario primario e tessuto mammario normale.

Sono stati selezionati **113 campioni tumorali e 113 campioni normali appaiati**, appartenenti agli stessi pazienti.

L'analisi è stata articolata nelle seguenti fasi:

1. Raccolta dei dati RNA-seq e dei metadati.

2. Controllo della qualità e preparazione della matrice dei conteggi.

3. Analisi dell'espressione genica differenziale mediante il pacchetto **DESeq2**.

4. Identificazione dei geni con espressione significativamente diversa tra tumore e tessuto normale.

5. Visualizzazione dei risultati attraverso grafici PCA, Volcano plot, MA plot e heatmap.

6. Analisi funzionale dei geni mediante Gene Ontology (GO), con particolare attenzione ai processi biologici (*Biological Process*).
 
## **5. Risultati principali**
L'analisi dell'espressione differenziale è stata condotta su 17.237 geni, utilizzando il modello statistico DESeq2 con un disegno appaiato per paziente.

Di questi, 17.147 geni hanno raggiunto la convergenza nella stima dei coefficienti, mentre 90 non hanno raggiunto la convergenza.Tra i geni convergenti, 13.641 hanno mostrato differenze di espressione statisticamente significative tra tessuto tumorale e normale, utilizzando una soglia di significatività corretta per test multipli (padj < 0,05).

I risultati comprendono geni con espressione aumentata e diminuita nel tessuto tumorale rispetto al tessuto normale.

## **6. Grafici e tabelle**
I risultati dell'analisi sono stati rappresentati attraverso diverse visualizzazioni:
### Grafici

- [PCA plot](results/plots/PCA_TCGA_BRCA.png)
- [Volcano plot](results/plots/volcano_plot_TCGA_BRCA.png)
- [MA plot](results/plots/MA_plot_TCGA_BRCA.png)
- [Heatmap delle distanze](results/plots/heatmap_distanze_TCGA_BRCA.png)

### Tabelle

- [Geni differenzialmente espressi](results/tables/geni_differenzialmente_espressi.csv)
- [Riepilogo del controllo qualità (QC)](results/tables/riepilogo_QC.csv)
- **PCA plot:** utilizzato per osservare la distribuzione dei campioni e le differenze globali tra tessuti tumorali e normali.

- **Volcano plot:** utilizzato per visualizzare i geni aumentati e diminuiti nel tessuto tumorale.

- **MA plot:** utilizzato per rappresentare la variazione dell'espressione genica in relazione all'espressione media.

- **Heatmap delle distanze:** utilizzata per visualizzare le somiglianze e le differenze tra i campioni.

- **Grafico delle dispersioni:** utilizzato per esaminare la variabilità dei conteggi genici.

Sono state inoltre generate tabelle contenenti i risultati dell'espressione differenziale e il riepilogo dei controlli di qualità.

## **7. Limiti dell'analisi**
L'analisi presenta alcuni limiti che devono essere considerati nell'interpretazione dei risultati.

- **Convergenza del modello:** 90 geni su 17.237 non hanno raggiunto la convergenza nella stima dei coefficienti. Questi geni sono stati esclusi dall'interpretazione biologica principale.

- **Variabilità dei campioni:** alcuni campioni hanno mostrato profili di espressione distanti dagli altri, evidenziando una possibile eterogeneità biologica o tecnica.

- **Gestione dei campioni duplicati:** durante la selezione iniziale sono stati identificati più file RNA-seq associati allo stesso campione tumorale. Dopo aver rimosso i duplicati tecnici, nei casi in cui erano disponibili più campioni tumorali dello stesso paziente, è stato selezionato quello con il maggior numero totale di conteggi. Questa scelta rappresenta un criterio operativo e non implica necessariamente una qualità biologica o tecnica superiore.

- **Analisi funzionale:** l'analisi Gene Ontology Biological Process non ha identificato termini significativamente arricchiti dopo la correzione per test multipli (FDR < 0,05).

- **Limiti interpretativi:** i risultati descrivono associazioni e differenze di espressione genica, ma non dimostrano relazioni causali né hanno finalità diagnostiche o cliniche.

## **8. Riferimenti bibliografici e fonti dei dati**
1. **National Cancer Institute - Genomic Data Commons (GDC).** Portale utilizzato per la ricerca, il download e l'accesso ai dati RNA-seq del progetto TCGA-BRCA. [https://portal.gdc.cancer.gov/](https://portal.gdc.cancer.gov/)

2. **The Cancer Genome Atlas (TCGA).** Progetto di ricerca genomica sul carcinoma mammario invasivo (TCGA-BRCA). [https://www.cancer.gov/ccg/research/genome-sequencing/tcga](https://www.cancer.gov/ccg/research/genome-sequencing/tcga)

3. **Heath, A. P. et al. (2021).** The NCI Genomic Data Commons. *Nature Genetics*, 53, 257–262. [https://doi.org/10.1038/s41588-021-00791-5](https://doi.org/10.1038/s41588-021-00791-5)

4. **Love, M. I., Huber, W., Anders, S. (2014).** Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550. [https://doi.org/10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)

5. **Colaprico, A. et al. (2016).** TCGAbiolinks: an R/Bioconductor package for integrative analysis of TCGA data. *Nucleic Acids Research*, 44(8), e71. [https://doi.org/10.1093/nar/gkv1507](https://doi.org/10.1093/nar/gkv1507)

6. **Yu, G. et al. (2012).** clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*, 16(5), 284–287. [https://doi.org/10.1089/omi.2011.0118](https://doi.org/10.1089/omi.2011.0118)

7. **Gene Ontology Consortium.** Database di riferimento per la classificazione e l'annotazione delle funzioni e dei processi biologici. [https://geneontology.org/](https://geneontology.org/)
# **Gene** **Expression** **Analysis in** **Breast** **Cancer**
**RNA-seq analysis of TCGA-BRCA data using R and DESeq2**

Personal bioinformatics project focused on gene expression analysis in breast cancer, based on publicly available data from The Cancer Genome Atlas (TCGA-BRCA).

The aim is to compare gene expression profiles between tumor and normal breast tissue using statistical analysis and biological data visualization.

## **2. Biological objective**
The biological objective of this project is to identify differences in gene expression between breast tumor tissue and normal breast tissue.

RNA-seq data analysis is used to identify genes showing significant expression changes and to evaluate the ability to distinguish between the two sample groups.

The analysis also aims to explore potential biological processes associated with the observed differences.

## **3. TCGA-BRCA dataset**
The data used in this project were obtained from the TCGA-BRCA (The Cancer Genome Atlas - Breast Invasive Carcinoma) project, accessed through the Genomic Data Commons (GDC) portal.

RNA-seq gene expression data generated using the STAR - Counts workflow were selected.

The final analysis includes 226 samples:

- 113 normal breast tissue samples (Solid Tissue Normal).

- 113 primary tumor samples (Primary Tumor).

The samples are organized into 113 patient-matched pairs, allowing a paired comparison between tumor and normal tissue.

## **4. Methodology and tools**
The analysis was performed using the **R** programming language and the **RStudio** development environment.

RNA-seq data were downloaded from the **Genomic Data Commons (GDC)** portal, selecting the TCGA-BRCA project and primary breast cancer and normal breast tissue samples.

A total of **113 paired tumor samples and 113 normal tissue samples** from the same patients were selected.

The analysis consisted of the following steps:

1. Collection of RNA-seq data and metadata.

2. Quality control and preparation of the count matrix.

3. Differential gene expression analysis using the **DESeq2** package.

4. Identification of genes showing significantly different expression between tumor and normal tissue.

5. Visualization of the results using PCA plots, Volcano plots, MA plots and heatmaps.

6. Functional analysis of genes using Gene Ontology (GO), focusing on Biological Processes.

## **5. Main results**
Differential gene expression analysis was performed on 17,237 genes using the DESeq2 statistical model with a patient-paired design.

Of these, 17,147 genes achieved coefficient convergence, while 90 did not reach convergence.

Among the converged genes, 13,641 showed statistically significant expression differences between tumor and normal tissue, using a multiple-testing adjusted significance threshold (padj < 0.05).

The results included genes with both increased and decreased expression in tumor tissue compared with normal tissue.

## **6. Figures and tables**
The analysis results were represented using several visualizations:
### Figures

- [PCA plot](results/plots/PCA_TCGA_BRCA.png)
- [Volcano plot](results/plots/volcano_plot_TCGA_BRCA.png)
- [MA plot](results/plots/MA_plot_TCGA_BRCA.png)
- [Sample distance heatmap](results/plots/heatmap_distanze_TCGA_BRCA.png)

### Tables

- [Differentially expressed genes](results/tables/geni_differenzialmente_espressi.csv)
- [Quality control (QC) summary](results/tables/riepilogo_QC.csv)
- **PCA plot:** used to examine sample distribution and global differences between tumor and normal tissues.

- **Volcano plot:** used to visualize genes with increased and decreased expression in tumor tissue.

- **MA plot:** used to represent changes in gene expression in relation to mean expression levels.

- **Sample distance heatmap:** used to visualize similarities and differences between samples.

- **Dispersion plot:** used to examine variability in gene counts.

Tables containing differential expression results and quality control summaries were also generated.

## **7. Limitations**
This analysis has several limitations that should be considered when interpreting the results.

- **Model convergence:** 90 out of 17,237 genes did not achieve coefficient convergence. These genes were excluded from the main biological interpretation.

- **Sample variability:** some samples showed expression profiles that differed from the others, indicating potential biological or technical heterogeneity.

- **Handling of duplicate samples:** during the initial selection, multiple RNA-seq files associated with the same tumor sample were identified. After removing technical duplicates, when multiple tumor samples from the same patient were available, the sample with the highest total read count was selected. This represents an operational selection criterion and does not necessarily indicate superior biological or technical quality.

- **Functional analysis:** Gene Ontology Biological Process analysis did not identify significantly enriched terms after multiple-testing correction (FDR < 0.05).

- **Interpretation limitations:** the results describe associations and differences in gene expression but do not establish causal relationships and are not intended for diagnostic or clinical use.

## **8. References and data sources**
1. **National Cancer Institute - Genomic Data Commons (GDC).** Portal used to search, download and access TCGA-BRCA RNA-seq data. [https://portal.gdc.cancer.gov/](https://portal.gdc.cancer.gov/)

2. **The Cancer Genome Atlas (TCGA).** Genomic research project on breast invasive carcinoma (TCGA-BRCA). [https://www.cancer.gov/ccg/research/genome-sequencing/tcga](https://www.cancer.gov/ccg/research/genome-sequencing/tcga)

3. **Heath, A. P. et al. (2021).** The NCI Genomic Data Commons. *Nature Genetics*, 53, 257–262. [https://doi.org/10.1038/s41588-021-00791-5](https://doi.org/10.1038/s41588-021-00791-5)

4. **Love, M. I., Huber, W., Anders, S. (2014).** Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550. [https://doi.org/10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)

5. **Colaprico, A. et al. (2016).** TCGAbiolinks: an R/Bioconductor package for integrative analysis of TCGA data. *Nucleic Acids Research*, 44(8), e71. [https://doi.org/10.1093/nar/gkv1507](https://doi.org/10.1093/nar/gkv1507)

6. **Yu, G. et al. (2012).** clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*, 16(5), 284–287. [https://doi.org/10.1089/omi.2011.0118](https://doi.org/10.1089/omi.2011.0118)

7. **Gene Ontology Consortium.** Reference database for the classification and annotation of biological functions and processes. [https://geneontology.org/](https://geneontology.org/)


