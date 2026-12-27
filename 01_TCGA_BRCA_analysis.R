#==============================================================================
#PROGETTO: ANALISI ESPRESSIONE GENICA DEL CARCINOMA MAMMARIO
#DATASET: TCGA-BRCA
#OBIETTIVO: ANALISI DIFFERENZIALE DELL ESPRESSIONE GENICA
#==============================================================================

# 1. Preparazione dell' ambiente

#==============================================================================

#Informazioni sulla versione di R
R.version.string

#Cartella di lavoro
getwd()

#installazione Bioconductor gestore di pacchetti per scaricare e analizzare dati
install.packages("BiocManager", repos = "https://cloud.r-project.org")
library(BiocManager)
BiocManager::version()

#installazione TCGAbiolinks pacchetto per interrogare il database GDC e 
# scaricare i dati RNA-seq del carcinoma mammario
BiocManager::install("TCGAbiolinks")
library(TCGAbiolinks)
packageVersion("TCGAbiolinks")

#installazione di DESeq2 pacchetto per analisi statistica dell'espressione 
# genica
BiocManager::install("DESeq2", ask = FALSE, update = FALSE) 
library(DESeq2)
packageVersion("DESeq2")
sessionInfo()

#==============================================================================

# 2. Interrogazione del database GDC

#==============================================================================

#Definizione della ricerca dei dati RNA-seq
query_brca <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = c("Primary Tumor","Solid Tissue Normal")
)
#verifica DNS risponde
readLines("https://api.gdc.cancer.gov/status", warn = FALSE)

#Esamino i risultati
risultati_brca <- getResults(query_brca) #estrae risultati
dim(risultati_brca) #restituisce righe e colonne
head(risultati_brca) #mostra le prime 6 righe
table(risultati_brca$sample_type) #conta quanti file app. a ciascuna tipologia
length(unique(risultati_brca$cases)) #conta casi/pazienti distinti

#Salvataggio dei metadati della ricerca GDC
write.csv(
  risultati_brca,
  "data/processed/TCGA_BRCA_file_manifest.csv",
  row.names = FALSE
)
file.exists("data/processed/TCGA_BRCA_file_manifest.csv") #confermo l esistenza
sum(duplicated(risultati_brca$cases))

#==============================================================================

# 3. Controllo dei metadati dei campioni 

#==============================================================================

table(risultati_brca$sample_type) #conta quanti file app. a ciascuna tipologia
str(risultati_brca) #fornisce struttura della tabella

length(unique(risultati_brca$sample_submitter_id)) #conta id. dei campioni
length(unique(risultati_brca$file_id)) #conta identificativi dei file
names(risultati_brca)
grep("sample",
     names(risultati_brca),value = TRUE) #verifico i nomi
length(unique(risultati_brca$sample.submitter_id)) #conta id. dei campioni
sum(duplicated(risultati_brca$sample.submitter_id)) #conta id. campioni ripetuti

#Individuiamo i duplicati
duplicati_campioni <- risultati_brca[
  duplicated(risultati_brca$sample.submitter_id) |
    duplicated(risultati_brca$sample.submitter_id, fromLast = TRUE),
]
duplicati_campioni[, c("file_id",
                       "sample.submitter_id",
                       "sample_type")]

#controllo se i file associati allo stesso campione hanno lo stesso workflow e 
# la stessa versione
duplicati_campioni[, c(
  "sample.submitter_id",
  "file_id",
  "analysis_workflow_type",
  "analysis_workflow_version",
  "state"
)] #si hanno uguali versioni

#controllo se i file duplicati hanno lo stesso identificativo di analisi
duplicati_campioni[, c(
  "sample.submitter_id",
  "file_id",
  "analysis_id"
)] #no sono di analisi diverse

#controllo date di aggiornamento
duplicati_campioni[, c(
  "sample.submitter_id",
  "file_id",
  "created_datetime",
  "updated_datetime"
)]

#controllo il checksum e formato dei file
duplicati_campioni[, c(
  "sample.submitter_id",
  "file_id",
  "md5sum",
  "data_format",
  "access",
  "analysis_id"
)]

#conclusione: i file associati allo stesso id di campione non sono copie identi
# che. Hanno impronte md5 differenti e provengono da analisi distinte

#controllo id dei casi e nomi dei file
duplicati_campioni[, c(
  "cases.submitter_id",
  "sample.submitter_id",
  "file_id",
  "md5sum"
)]

#alcuni campioni app. allo stesso paziente, hanno file id differenti, hanno 
#checksum differenti,hanno analisi differenti

#controllo quanti file duplicati sono associati a ciascun paziente
table(duplicati_campioni$cases.submitter_id)
#distinguo i duplicati di paziente da quelli di campione
table(duplicati_campioni$sample.submitter_id)

#i 10 file corrispondo a 5 campioni ripetuti nel catalogo GDC. Per l analisi 
# non dovrò contare 2 volte lo stesso campione in DESeq2. Bisognerà scegliere.

#controllo se i 2 file di ogni campione hanno stessa dimensione
duplicati_campioni[, c(
  "sample.submitter_id",
  "file_id",
  "file_size"
)]
# i file hanno dimensione diversa quindi non sono identici

#confronto i metadati
duplicati_campioni[, c(
  "sample.submitter_id",
  "file_id",
  "created_datetime",
  "updated_datetime",
  "analysis_id",
  "analysis_workflow_version",
  "data_release",
  "file_size"
)]

#cerco nei risultati del GDC le colonne che contengono aliquote, porzioni e 
# analiti
grep(
  "aliquot|portion|analyte",
  names(risultati_brca),
  value = TRUE,
  ignore.case = TRUE
) #non trova colonne con questo nome

names(risultati_brca)

#recupero dati clinici da TCGA-BRCA
GDCquery_clinic(
  project = "TCGA-BRCA",
  type = "clinical"
)
dati_clinici <- GDCquery_clinic(
  project ="TCGA-BRCA",
  type = "clinical"
)
dim(dati_clinici)
names(dati_clinici)

head(dati_clinici$submitter_id)

#Ora devo ricavare dal codice del campione il codice del paziente per collegare 
# i 2 dataset

#Estrazione codice paziente dai campioni RNA-seq
risultati_brca$patient_id <- substr(
  risultati_brca$sample.submitter_id,
  1,12
)
#Verifica dei pazienti presenti in entrambi i dataset
sum(unique(risultati_brca$patient_id) %in%
      dati_clinici$submitter_id)

#Distribuzione dei tipi di campione
table(risultati_brca$sample_type)

#Preparazione dei dati clinici
clinici_selezionati <- dati_clinici[
  !
    duplicated(dati_clinici$submitter_id),
] #mantengo una sola riga per paziente

dim(clinici_selezionati)
sum(duplicated(clinici_selezionati$submitter_id))


#Identificare i pazienti mancanti
pazienti_senza_rna <- setdiff(
  clinici_selezionati$submitter_id,
  unique(risultati_brca$patient_id)
)
length(pazienti_senza_rna)

#Integrazione dei dati clinici e molecolari
pazienti_comuni <- intersect(
  unique(risultati_brca$patient_id),
  clinici_selezionati$submitter_id
)  
length(pazienti_comuni)

#==============================================================================

# 4. Esplorazione delle variabili cliniche

#==============================================================================

#Visualizazione delle variabili cliniche disponibili
names(clinici_selezionati)

#verifico disponibilitò sui recettori ER,PR, HER2
grep("er|pr|her2|receptor",
     names(clinici_selezionati),
     value = TRUE,
     ignore.case = TRUE) #non sono presenti

#cerco caratteristiche del tumore
grep("stage|grade|diagnosis|histologic",
     names(clinici_selezionati),
     value = TRUE,
     ignore.case = TRUE)

#conto quanti pazienti app. a ciascuno stadio del tumore
table(clinici_selezionati$ajcc_pathologic_stage,
      useNA = "ifany")

#verifico il grado istologico
table(clinici_selezionati$tumor_grade,
      useNA = "ifany") #non utilizabile

#verifico età pazienti
summary(clinici_selezionati$age_at_index)

#istogramma età
hist(clinici_selezionati$age_at_index,
     main="età della diagnosi",
     xlab= "età",
     ylab="numero dei pazienti",
     col= "lightblue")

#controllo il sesso
table(clinici_selezionati$sex_at_birth,
      useNA = "ifany")

#Verifica campioni tumorali e normali appaiati
tumorali <- risultati_brca[
  risultati_brca$sample_type == "Primary Tumor" ,]
dim(tumorali)

table(risultati_brca$sample_type)
unique(risultati_brca$sample_type)

#creo il gruppo campioni normali
normali <- risultati_brca[
  risultati_brca$sample_type == 
    "Solid Tissue Normal",]
dim(normali)

#Verifico quanti pazienti hanno sia campione tumorale che normale
pazienti_tumore <- unique(tumorali$patient_id)
pazienti_normale <- unique(normali$patient_id)
pazienti_appaiati <- intersect(
  pazienti_tumore,
  pazienti_normale
)
length(pazienti_appaiati)

#verifico quanti campioni normali e quanti tumorali app ai pazienti
sum(normali$patient_id %in% pazienti_appaiati)
sum(tumorali$patient_id %in% pazienti_appaiati)

#individuo i pazienti con piu campioni 
table(table(tumorali$patient_id))

#verifico distribuzione dei campioni tumorali ai 113 pazienti appaiati
table(table(tumorali$patient_id[
  tumorali$patient_id %in%
    pazienti_appaiati
]))
#identifico le 4 pazienti con piu campioni
frequenza_tumorali <- table(tumorali$patient_id)
frequenza_tumorali[frequenza_tumorali>1]

frequenza_appaiate <- table(
  tumorali$patient_id[
    tumorali$patient_id %in%
      pazienti_appaiati
  ]
)
frequenza_appaiate[frequenza_appaiate > 1]

#verifico se i duplicati trovati precedentemente corrispondono a questi multipli
duplicati_appaiati <- duplicati_campioni[
  duplicati_campioni$patient_id
  %in% pazienti_appaiati,]
dim(duplicati_appaiati) #non corrispondono

#verifico id campioni tumorali delle 4 pazienti, insieme a id dei file
tumorali_multipli <- tumorali[
  tumorali$patient_id %in%
    names(frequenza_appaiate[frequenza_appaiate >1]),
]
tumorali_multipli[, c(
  "patient_id",
  "sample.submitter_id",
  "file_id",
  "analysis_id"
)]

tumorali_multipli[
  , c("patient_id",
      "sample.submitter_id",
      "file_size",
      "md5sum",
      "updated_datetime")
]

tumorali_multipli[, c(
  "sample.submitter_id",
  "analysis_workflow_type",
  "analysis_workflow_version"
)]

#isolo i file con lo stesso identificativo per avere un confronto
duplicati_stesso_campione <- tumorali_multipli[
  duplicated(tumorali_multipli$sample.submitter_id) |
    duplicated(tumorali_multipli$sample.submitter_id,
               fromLast = TRUE),
]
duplicati_stesso_campione[, c(
  "patient_id",
  "sample.submitter_id",
  "file_id",
  "analysis_workflow_version",
  "md5sum"
)]

#COME CRITERIO MANTENGO SOLO I FILE PIU AGGIORNATI NEI DUPLICATI
tumorali_ordinati <- tumorali[
  order(tumorali$updated_datetime, decreasing = TRUE),
]

#Creo tabella definitiva
tumorali_finali <- tumorali_ordinati[
  !duplicated(tumorali_ordinati$sample.submitter_id),
]
dim(tumorali_finali)

#Riassunto:
# 1106 file tumorali selezionati
# 113 campioni normali
# 113 pazienti presenti in entrambi i grouppi
# file con sample.submitter_id ripetuto: mantenuto il piu recente
# manifest originale conservato

#==============================================================================

# 5. Selezione e download dei dati RNA-seq

#==============================================================================

#Selezione delle 113 pazienti appaiate
tumorali_appaiati <- 
  tumorali_finali[tumorali_finali$patient_id %in%
                    pazienti_appaiati,]
dim(tumorali_appaiati)

#Selezione dei campioni normali appaiati
normali_appaiati <- 
  normali[normali$patient_id %in% 
            pazienti_appaiati,]
dim(normali_appaiati)

#Abbiamo 117 campioni tumorali, 113 normali, 113 appaiati

#Controllo i pazienti che hanno piu campioni tumorali
table(table(tumorali_appaiati$patient_id))

#Verifico i campioni tumorali multipli e le relative date
tumorali_appaiati[tumorali_appaiati$patient_id %in%
                    names(frequenza_tumorali[frequenza_tumorali > 1]),
                  c("patient_id",
                    "sample.submitter_id",
                    "created_datetime",
                    "updated_datetime")]

#Verifico ora le date di prelievo dei pazienti con campione singolo
pazienti_singoli <- 
  names(frequenza_tumorali[frequenza_tumorali == 1])

tumorali_singoli <- 
  tumorali_appaiati[tumorali_appaiati$patient_id %in%
                      pazienti_singoli,]

table(as.Date(tumorali_singoli$created_datetime)) 
#tutti e 109 hanno created_datetime nel 13 dicembre 2021

#ora identifico il campione del 2022 per decidere come trattarlo
tumorali_appaiati[as.Date(tumorali_appaiati$created_datetime) !=
                    as.Date("2021-12-13"),
                  c("patient_id",
                    "sample.submitter_id",
                    "created_datetime")]

# 1 paziente su 4 ha un doppio campione con date diverse quindi mantengo il 
# campione con data uguale alla data degl altri

#Verifico per altri 3 i metadatiù
table(tumorali_singoli$analysis_workflow_type)
table(tumorali_singoli$analysis_workflow_version)

#verifica workflow dei 6 campioni tumorali multipli rimanenti
tumorali_appaiati[
  tumorali_appaiati$patient_id %in% c(
    "TCGA-A7-A0DB",
    "TCGA-A7-A0DC",
    "TCGA-A7-A13E"),
]
multipli_da_confrontare <- tumorali_appaiati[
  tumorali_appaiati$patient_id %in% c(
    "TCGA-A7-A0DB",
    "TCGA-A7-A0DC",
    "TCGA-A7-A13E"),
]
dim(multipli_da_confrontare)

#Dopo aver isolato i 6 campioni delle 3 pazienti verifico il workflow
multipli_da_confrontare[, c(
  "patient_id",
  "sample.submitter_id",
  "analysis_workflow_type",
  "analysis_workflow_version"
)]
#workflow identico non vale come criterio per setacciare

#provo con update_datetime
multipli_da_confrontare[, c(
  "patient_id",
  "sample.submitter_id",
  "updated_datetime"
)]
summary(as.Date(tumorali_singoli$updated_datetime))
#non vale neanche questo tutti identici

View(risultati_brca)
names(risultati_brca)

#Provo con data_category
table(tumorali_singoli$data_category)
table(multipli_da_confrontare$data_category)
unique(tumorali_singoli$data_category)
unique(multipli_da_confrontare$data_category)
#provo con experimental_strategy
table(tumorali_singoli$experimental_strategy)
table(multipli_da_confrontare$experimental_strategy)
#provo con cases
multipli_da_confrontare[, c("patient_id", "cases.submitter_id")]
head(tumorali_singoli[, c("patient_id", "cases.submitter_id")])

#provo con tutti i metadati
confronto_metadati <- data.frame(
  metadato = names(tumorali_singoli),
  singoli = sapply(tumorali_singoli, function(x) length(unique(x))),
  multipli = sapply(multipli_da_confrontare, function(x) length(unique(x)))
)
confronto_metadati

colonne_confrontabili <- names(tumorali_singoli)[
  sapply(tumorali_singoli, function(x) length(unique(x)) == 1)
]
confronto_valori <- data.frame(
  metadato = colonne_confrontabili,
  valore_singoli = sapply(tumorali_singoli[, colonne_confrontabili], 
                          function(x) as.character(unique(x)[1])),
  valori_multipli = sapply(multipli_da_confrontare[, colonne_confrontabili], 
                           function(x) paste(unique(x), collapse = "; "))
)
confronto_valori
#Niente non contengo differenze documentate nei metadati
# rinvio selezione alla fase di controllo dei dati RNA-seq

#PREPARAZIONE DEGLI IDENTIFICATIVI DEI CAMPIONI
barcodes_selezionati <- unique(c(
  tumorali_appaiati$sample.submitter_id,
  normali_appaiati$sample.submitter_id
))
length(barcodes_selezionati)

#Preparazione della query GDC

#Query GDC per i campioni selezionati
library(TCGAbiolinks)

query_appaiati <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  barcode = barcodes_selezionati
)

#Verifico che i campioni selezionati siano giusti prima del download
risultati_query_appaiati <- getResults(query_appaiati) 
dim(risultati_query_appaiati) #abbiamo 2 di discrepanza 232vs230

sum(duplicated(risultati_query_appaiati$sample.submitter_id)) #2 duplicati

risultati_query_appaiati[
  duplicated(risultati_query_appaiati$sample.submitter_id) |
    duplicated(risultati_query_appaiati$sample.submitter_id, fromLast = TRUE),
  c("sample.submitter_id", "file_id", "updated_datetime")
]

#Verifico pipline,dimensione e checksum dei 4 file
risultati_query_appaiati[
  duplicated(risultati_query_appaiati$sample.submitter_id) |
    duplicated(risultati_query_appaiati$sample.submitter_id, fromLast = TRUE),
  c("sample.submitter_id", "file_size", "md5sum",
    "analysis_workflow_version", "created_datetime")
] #non ci sono differenze significative si elimineranno anche questi dopo

table(risultati_query_appaiati$sample_type) #119 tumor e 113 normal tissue

#Salvo i risultati della query come manifest
write.csv(
  risultati_query_appaiati,
  "data/raw/manifest_TCGA_BRCA_appaiati.csv",
  row.names = FALSE
)

#procedo col download dei 232
GDCdownload(query_appaiati,
            method = "api",
            directory = "data/raw")

#Controllo dei file RNA-seq
file_esempio <- list.files(
  "data/raw/TCGA-BRCA/Transcriptome_Profiling/Gene_Expression_Quantification",
  pattern = "gene_counts.tsv$",
  recursive = TRUE,
  full.names = TRUE
)[1]

readLines(file_esempio, n = 8)

dati_esempio <- read.delim(
  file_esempio,
  skip = 1,
  header = TRUE,
  sep = "\t"
)
dim(dati_esempio)
names(dati_esempio)

#osservo i geni e conteggi
head(dati_esempio[, c(
  "gene_id",
  "gene_name",
  "gene_type",
  "unstranded"
)])

str(dati_esempio$unstranded)
sum(is.na(dati_esempio$unstranded))

#verifico unicità degli identificativi
sum(duplicated(dati_esempio$gene_id))

#verifico quante righe sono geni
table(dati_esempio$gene_id)
table(dati_esempio$gene_type) 

#Selezione dei geni protein-coding
geni_protein <- dati_esempio[
  dati_esempio$gene_type == 
    "protein_coding",
]
dim(geni_protein)
unique(geni_protein$gene_type)

sum(geni_protein$unstranded < 0 )
sum(is.na(geni_protein$unstranded))
#per i file ho 19962 geni, 9 colonne,0 negativi, 0 valori mancanti, 0 duplicati

summary(geni_protein$unstranded)

#conto quanti geni hanno conteggio 0
sum(geni_protein$unstranded == 0 )
mean(geni_protein$unstranded == 0 )*100
#conto quanti geni sono poco espressi <10
sum(geni_protein$unstranded < 10 )

#preparo tabella riassuntiva
riepilogo_espressione <- data.frame(
  categoria = c("Totale", "Zero", "Da 1 a 9", "Almeno 10"),
  numero = c(
    length(geni_protein$unstranded),
    sum(geni_protein$unstranded == 0),
    sum(geni_protein$unstranded > 0 & geni_protein$unstranded < 10),
    sum(geni_protein$unstranded >= 10)
  )
)

riepilogo_espressione

#salvo il file
write.csv(
  riepilogo_espressione,
  "results/tables/riepilogo_espressione_primo_campione.csv",
  row.names = FALSE
)
file.exists("results/tables/riepilogo_espressione_primo_campione.csv")

#Collego i 232 file al relativo file_id e barcode cosi da poter confrontare i
# 2barcode con file duplicati e i 6 campioni biologici multipli
file_rnaseq <- list.files(
  "data/raw/TCGA-BRCA/Transcriptome_Profiling/Gene_Expression_Quantification",
  pattern = "gene_counts.tsv$",
  recursive = TRUE,
  full.names = TRUE
)
length(file_rnaseq)

#controllo organizzazione cartelle GDC
basename(dirname(file_rnaseq))[1:10]
#verifico che UUID delle cartelle corrispondano ai file_id
cartelle_id <- basename(dirname(file_rnaseq))

sum(cartelle_id %in% risultati_query_appaiati$file_id)
#creo tab che associa ogni file al suo barcode
indice_file <- match(
  cartelle_id,
  risultati_query_appaiati$file_id
)
metadati_file <- risultati_query_appaiati[indice_file, ]

sum(is.na(metadati_file$file_id))
#controllo che ci siano i barcode
head(metadati_file$sample.submitter_id, 10)
#controllo quali compaiono piu di una volta
duplicati_barcode <- metadati_file[
  duplicated(metadati_file$sample.submitter_id) |
    duplicated(metadati_file$sample.submitter_id, fromLast = TRUE),
]
dim(duplicati_barcode)

table(duplicati_barcode$sample.submitter_id)
#perfetto sono esattamente i 2 barcode trovati nell esploraz dei metadati

#trovo rispettivi file_id e percorsi
duplicati_barcode[, c(
  "sample.submitter_id",
  "file_id"
)]

indice_duplicati <- match(
  duplicati_barcode$file_id,
  cartelle_id
)
percorsi_duplicati <- data.frame(
  barcode = duplicati_barcode$sample.submitter_id,
  file_id = duplicati_barcode$file_id,
  percorso = file_rnaseq[indice_duplicati]
)

percorsi_duplicati

#uso read.delim() per leggere conteggi grezzi
dati_duplicati <- lapply(
  percorsi_duplicati$percorso,
  read.delim,
  skip = 1,
  header = TRUE
)
length(dati_duplicati)

#controllo se hanno tutti stesso numero di righe e colonne
sapply(dati_duplicati, dim)
#controllo id dei geni siano allineati 
all(
  dati_duplicati[[1]]$gene_id ==
    dati_duplicati[[2]]$gene_id
)
all(
  dati_duplicati[[3]]$gene_id ==
    dati_duplicati[[4]]$gene_id
)

#seleziono i geni protein coding
dati_duplicati_protein <- lapply(
  dati_duplicati,
  function(x) x[x$gene_type == "protein_coding", ]
)
sapply(dati_duplicati_protein, nrow)

#confronto i due file del barcode TCGA-A7-A13E-01A.
differenze_A13E <- data.frame(
  gene_id = dati_duplicati_protein[[1]]$gene_id,
  gene_name = dati_duplicati_protein[[1]]$gene_name,
  file_1 = dati_duplicati_protein[[1]]$unstranded,
  file_2 = dati_duplicati_protein[[2]]$unstranded
)

differenze_A13E$differenza <- abs(
  differenze_A13E$file_1 - differenze_A13E$file_2
) 
head(differenze_A13E)

#confronto tot dei conteggi
sum(differenze_A13E$file_1)
sum(differenze_A13E$file_2)
summary(differenze_A13E$differenza)
#mantengo file col maggior numero di conteggi Scelta operativa non qualitativa 

#esamino il secondo barcode TCGA-A7-A0DB-01A.
sum(dati_duplicati_protein[[3]]$unstranded)

sum(dati_duplicati_protein[[4]]$unstranded)
#mantengo file col maggior numero di conteggi Scelta operativa non qualitativa

#identifico i file id del file 1 e del file 4 e aggiorno i metadati
percorsi_duplicati[, c("barcode", "file_id")]

#aggiorno selezione

#file duplicati da escludere
file_id_scartati <- percorsi_duplicati$file_id[c(2, 3)]

# Individuazione dei file da escludere
indici_scarto <- which(cartelle_id %in% file_id_scartati)

# Aggiornamento dei vettori e dei metadati
file_rnaseq <- file_rnaseq[-indici_scarto]
cartelle_id <- cartelle_id[-indici_scarto]
metadati_file <- metadati_file[-indici_scarto, ]

#verifico
length(file_rnaseq)
dim(metadati_file)
sum(duplicated(metadati_file$sample.submitter_id))

#CONTROLLO IL PRIMO FILE
dati_primo <- read.delim(
  file_rnaseq[1],
  skip = 1,
  header = TRUE
)

geni_primo <- dati_primo[
  dati_primo$gene_type == "protein_coding",
]
dim(geni_primo)

#controllo i 230 file
controllo_geni <- sapply(file_rnaseq, function(percorso) {
  
  dati <- read.delim(percorso, skip = 1, header = TRUE)
  
  geni <- dati$gene_id[dati$gene_type == "protein_coding"]
  
  identical(geni_primo$gene_id, geni)
})

table(controllo_geni)

#esclusione dei file duplicati da 232 a 230 
head(file_rnaseq)

cartelle_id <- basename(dirname(file_rnaseq))

file_id_scartati <- c(
  "4b96ee43-874c-4fa6-b5ce-08caf37ef2e1",
  "6efd37a6-1669-4cdd-95b6-60c688e1e236"
)

sum(cartelle_id %in% file_id_scartati)

file_rnaseq <- file_rnaseq[
  !cartelle_id %in%
    file_id_scartati
] 
length(file_rnaseq)

#===============================================================================
 
# 6. Costruzione della matrice dei conteggi 

#===============================================================================

#Estrazione conteggi primo campione
dati_primo <- read.delim(
  file_rnaseq[1],
  skip = 1,
  header = TRUE
) 

geni_primo <- dati_primo[
  dati_primo$gene_type ==
    "protein_coding",
]

conteggi_primo <- geni_primo$unstranded
length(conteggi_primo)

#Estrazione conteggi da tutti i campioni
lista_conteggi <- lapply(file_rnaseq, function(percorso) {
  dati <- read.delim(percorso, skip = 1, header = TRUE)
  geni <- dati[dati$gene_type == "protein_coding", ]
  geni$unstranded
})
length(lista_conteggi)

#verifico che ogni campione contenga 19962 conteggi
sapply(lista_conteggi, length)
table(sapply(lista_conteggi, length))

#costruzione matrice
matrice_conteggi <- do.call(cbind, lista_conteggi)
dim(matrice_conteggi)
# 19962 righe e 230 colonne

#inserisco id dei geni come nomi delle righe
rownames(matrice_conteggi) <- geni_primo$gene_id
head(rownames(matrice_conteggi))

#assegno i nomi alle colonne
head(metadati_file$sample.submitter_id)
exists("risultati_quary_appaiati")

file.exists("data/raw/manifest_TCGA_BRCA_appaiati.csv")
exists("query_appaiati")
risultati_query_appaiati <- getResults(query_appaiati)

#recupero i metadati
ls()
dim(risultati_query_appaiati)

cartelle_id <- basename(dirname(file_rnaseq))

indice_file <- match(
  cartelle_id,
  risultati_query_appaiati$file_id
)

metadati_file <- risultati_query_appaiati[indice_file, ]

dim(metadati_file)
sum(is.na(metadati_file$file_id))

#assegno barcode alle colonne
colnames(matrice_conteggi) <- metadati_file$sample.submitter_id
head(colnames(matrice_conteggi))
sum(is.na(colnames(matrice_conteggi)))

#verifico duplicati
sum(duplicated(colnames(matrice_conteggi)))

#salvo matrice conteggi e metadati
saveRDS(matrice_conteggi,
        "data/processed/matrice_conteggi.rds")
saveRDS(
  metadati_file,
  "data/processed/metadati_file.rds"
)
file.exists("data/processed/matrice_conteggi.rds")
file.exists("data/processed/metadati_file.rds")

#Controllo qualità matrice

sum(matrice_conteggi <0)
#Controllo che tutti i valori siano interi req per DESeq2
all(matrice_conteggi == round(matrice_conteggi))
#Controllo distribuzione
totale_per_campione <- colSums(matrice_conteggi)

summary(totale_per_campione)
#Calcolo la variazione dei conteggi con coeff di variazione
sd(totale_per_campione) / mean(totale_per_campione) #circa 25,3%

#Creo istogramma per visualizzazione
hist(
  totale_per_campione,
  breaks = 30,
  main = "Distribuzione dei conteggi totali per campione",
  xlab = "Conteggi totali",
  col = "lightblue"
)

#identifico campioni estremi 
sort(totale_per_campione) [1:10]
sort(totale_per_campione, decreasing=TRUE) [1:10]

#verifico se i conteggi minori son tumorali o no
metadati_file[
  match(names(sort(totale_per_campione))[1:10],
        metadati_file$sample.submitter_id),
  c("sample.submitter_id", "sample_type")
]

#verifico se i conteggi maggiori son tumorali o no
metadati_file[
  match(
    names(sort(totale_per_campione, decreasing = TRUE))[1:10],
    metadati_file$sample.submitter_id
  ),
  c("sample.submitter_id", "sample_type")
]

#Confronto distribuzione dei conteggi tra i 2 gruppi
boxplot(
  totale_per_campione ~ metadati_file$sample_type,
  main = "Conteggi totali: tumori vs normali",
  xlab = "Tipo di campione",
  ylab = "Conteggi totali",
  col = "lightblue"
)

#Controllo geni poco espressi
somma_per_gene <- rowSums(matrice_conteggi)

summary(somma_per_gene)

sum(somma_per_gene==0)
sum(somma_per_gene<100)

geni_per_campione <- rowSums(matrice_conteggi >=10)
summary(geni_per_campione)

sum(geni_per_campione >=10)

#controllo qualita ed espressione genica
riepilogo_QC <- data.frame(
  campioni = ncol(matrice_conteggi),
  geni = nrow(matrice_conteggi),
  geni_zero = sum(somma_per_gene == 0),
  geni_sotto_100 = sum(somma_per_gene < 100),
  geni_filtro = sum(geni_per_campione >= 10)
)
riepilogo_QC

write.csv(
  riepilogo_QC,
  "results/tables/riepilogo_QC.csv",
  row.names = FALSE
)

#verifico quanti campioni
table(metadati_file$sample_type)
#117 vs 113 4 campioni tumorali in piu derivano da pazienti con piu campioni 

#calcolo quanti campioni a ciascuna paziente
tumorali_matrice <- metadati_file[
  metadati_file$sample_type == "Primary Tumor",
]

patient_id_tumori <- substr(
  tumorali_matrice$sample.submitter_id,
  1, 12
)

table(table(patient_id_tumori))

#identifico le 4 coppie
frequenza_tumori <- table(patient_id_tumori)

frequenza_tumori[frequenza_tumori > 1]

#cerco barcode
tumorali_multipli <- tumorali_matrice[
  patient_id_tumori %in%
    names(frequenza_tumori[frequenza_tumori > 1]),
]

tumorali_multipli[
  , c("sample.submitter_id", "file_id")
]

#Confronto qualita campioni con tabella
barcode_multipli <- tumorali_multipli$sample.submitter_id

indice_multipli <- match(
  barcode_multipli,
  colnames(matrice_conteggi)
)

confronto_multipli <- data.frame(
  barcode = barcode_multipli,
  paziente = substr(barcode_multipli, 1, 12),
  conteggi_totali = colSums(
    matrice_conteggi[, indice_multipli, drop = FALSE]
  ),
  geni_espressi = colSums(
    matrice_conteggi[, indice_multipli, drop = FALSE] >= 10
  )
)

confronto_multipli

#Confronto gl appaiamenti prima paziente A7-A13E
confronto_A13E <- data.frame(
  gene_id = rownames(matrice_conteggi),
  campione_01A = matrice_conteggi[, "TCGA-A7-A13E-01A"],
  campione_01B = matrice_conteggi[, "TCGA-A7-A13E-01B"]
)

head(confronto_A13E)

confronto_multipli[
  order(confronto_multipli$paziente),
]

library(DESeq2)

fattori_dimensione <- colSums(matrice_conteggi)

summary(fattori_dimensione)

#isolo 8 campioni
fattori_multipli <- fattori_dimensione[indice_multipli]

conteggi_normalizzati <- sweep(
  matrice_conteggi[, indice_multipli],
  2,
  fattori_multipli / 1000000,
  "/"
)
summary(colSums(conteggi_normalizzati))
#Non emergono differenze.... Mantengo ancora i campioni con piu conteggi non
# per una scelta qualitativa, ma perche è riproducibile...

#Selezione di un campione tumorale per paziente
tabella_tumori <- data.frame(
  barcode = colnames(matrice_conteggi),
  paziente = substr(colnames(matrice_conteggi), 1, 12),
  tipo = metadati_file$sample_type,
  conteggi_totali = colSums(matrice_conteggi)
)

tabella_tumori <- tabella_tumori[
  tabella_tumori$tipo == "Primary Tumor",
]

tabella_tumori <- tabella_tumori[
  order(
    tabella_tumori$paziente,
    -tabella_tumori$conteggi_totali
  ),
]

tumori_finali <- tabella_tumori[
  !duplicated(tabella_tumori$paziente),
]

dim(tumori_finali)

length(unique(tumori_finali$paziente))

#Recupero i 113 tessuti normali corrispondenti
tabella_normali <- data.frame(
  barcode = colnames(matrice_conteggi),
  paziente = substr(colnames(matrice_conteggi), 1, 12),
  tipo = metadati_file$sample_type
)

tabella_normali <- tabella_normali[
  tabella_normali$tipo == "Solid Tissue Normal",
]

normali_finali <- tabella_normali[
  match(tumori_finali$paziente, tabella_normali$paziente),
]

dim(normali_finali)
sum(is.na(normali_finali$barcode))

#SELEZIONE MATRICE APPAIATA
barcode_finali <- c(
  tumori_finali$barcode,
  normali_finali$barcode
)

matrice_appaiata <- matrice_conteggi[
  ,
  barcode_finali
]
dim(matrice_appaiata)

#Verifico metadati
table(metadati_file$sample_type[
  match(colnames(matrice_appaiata), metadati_file$sample.submitter_id)
])

#Preparazione dei metadati per DESeq2
#Associo i metadati all ordine delle colonne della matrice
indice_meta <- match(
  colnames(matrice_appaiata),
  metadati_file$sample.submitter_id
)
sum(is.na(indice_meta))

#Creo la tabella dei metadati nell ordine della matrice
metadati_appaiati <- data.frame(
  patient_id = substr(
    colnames(matrice_appaiata), 1, 12
  ),
  condition = metadati_file$sample_type[indice_meta]
)
table(metadati_appaiati$patient_id)
sum(duplicated(metadati_appaiati$patient_id))
table(metadati_appaiati$condition) #113 e 113 ok

#Verifico che le condizioni siano nell ordine giusto rispetto alla matrice
head(data.frame(
  barcode = colnames(matrice_appaiata),
  patient_id = metadati_appaiati$patient_id,
  condition = metadati_appaiati$condition
), 10)

#Verifico l ordine dei campioni della matrice e nei metadati
stopifnot(
  identical(
    colnames(matrice_appaiata),
    metadati_file$sample.submitter_id[indice_meta]
  )
)

#==============================================================================

#7. ANALISI DIFFERENZIALE CON DESeq2

#==============================================================================
#Preparazione dei dati per DESeq2

# Converto le condizioni in fattori
metadati_appaiati$patient_id <- factor(
  metadati_appaiati$patient_id
)

metadati_appaiati$condition <- factor(
  metadati_appaiati$condition,
  levels = c("Solid Tissue Normal", "Primary Tumor")
)

# Associo i nomi delle righe ai campioni della matrice
rownames(metadati_appaiati) <- colnames(matrice_appaiata)

levels(metadati_appaiati$condition)

# Creazione dell oggetto DEseq2
dds <- DESeqDataSetFromMatrix(
  countData = matrice_appaiata,
  colData = metadati_appaiati,
  design = ~ patient_id + condition
)

dds

summary(assay(dds))
summary(as.vector(assay(dds)))

metadati_appaiati$condition <- factor(
  metadati_appaiati$condition,
  levels = c("Solid Tissue Normal", "Primary Tumor"),
  labels = c("Normal", "Tumor")
)

design = ~ patient_id + condition

levels(metadati_appaiati$condition)
design(dds)

#Filtraggio dei geni a bassa espressione

filtro <- rowSums(counts(dds) >= 10) >= 10

dds <- dds[filtro, ]
dim(dds)

#Analisi differenziale dell'espressione genica

dds <- DESeq(dds)

sum(!mcols(dds)$betaConv)
table(mcols(dds)$betaConv, useNA="ifany")
#ho 90 geni che non convergono nella stima dei coeff. beta

dds <- nbinomWaldTest(dds, maxit = 1000)
#anche aumentando interazioni i geni non convergono
resultsNames(dds)

#Estrazione dei risultati differenziali
risultati_DE <- results(
  dds,
  name = "condition_Primary.Tumor_vs_Solid.Tissue.Normal"
)
summary(risultati_DE)

#Imposto soglia statistica piu rigorosa da 0,1 a 0,05
sum(risultati_DE$padj < 0.05, na.rm = TRUE)
sum(is.na(risultati_DE$padj))
#il numero di geni significativi è del 79,5%
summary(risultati_DE$log2FoldChange)

#Verifico che i risultati siano robusti
head(
  as.data.frame(risultati_DE[order(risultati_DE$padj), ]),
  10
)

#Verifico identificativi originali per associarli a simboli biologici
head(rownames(risultati_DE), 10)

#Controllo se il database di annotazione è installato
print(requireNamespace("org.Hs.eg.db", quietly = TRUE)) #non è installato

#installo pacchetto per trasformare gli id Ensembl nei simboli dei geni umani
BiocManager::install("org.Hs.eg.db")
library(org.Hs.eg.db)
search()

#Preparo id Ensembl, rimuovo versione numerica dagli id
id_ensembl <- sub(
  "\\..*",
  "",
  rownames(risultati_DE)
)
head(id_ensembl, 10)

#Associo gli ID ai simboli genici
annotazione_geni <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(id_ensembl),
  keytype = "ENSEMBL",
  columns = c("SYMBOL", "GENENAME")
)
dim(annotazione_geni)
head(annotazione_geni)

#verifico quanti id Ensembl sono ripetuti
sum(duplicated(annotazione_geni$ENSEMBL))

#verifico se i duplicati hanno simboli genici diversi o sono ripetizioni
duplicati_annotazione <- annotazione_geni[
  duplicated(annotazione_geni$ENSEMBL) |
    duplicated(annotazione_geni$ENSEMBL, fromLast = TRUE),
]

head(duplicati_annotazione, 15)

#controllo quanti id sono coinvolti
length(unique(duplicati_annotazione$ENSEMBL))
table(table(duplicati_annotazione$ENSEMBL)) 
# 57 id compaiono 2 volte; 1 compare 3 volte = 59 righe duplicate

#controllo quanti simboli mancano
sum(is.na(annotazione_geni$SYMBOL))
sum(annotazione_geni$SYMBOL == "", na.rm = TRUE)

#per ogni gene mantengo una sola annotazione, quella con simbolo
annotazione_geni_pulita <- annotazione_geni[
  !is.na(annotazione_geni$SYMBOL),
]

annotazione_geni_pulita <- annotazione_geni_pulita[
  !duplicated(annotazione_geni_pulita$ENSEMBL),
]

dim(annotazione_geni_pulita)

#controllo quanti geni nei risultati trovano corrispondenza
sum(id_ensembl %in% annotazione_geni_pulita$ENSEMBL)

length(id_ensembl)
length(unique(id_ensembl))
length(unique(annotazione_geni_pulita$ENSEMBL))

#creo tabella risultati DESeq2 con simboli genici lasciando NA dove manca
risultati_tabella <- as.data.frame(risultati_DE)

risultati_tabella$ENSEMBL <- rownames(risultati_tabella)

risultati_annotati <- merge(
  risultati_tabella,
  annotazione_geni_pulita,
  by = "ENSEMBL",
  all.x = TRUE
)
dim(risultati_annotati)
head(risultati_annotati)

#uniformo gli id
risultati_tabella$ENSEMBL <- sub(
  "\\..*",
  "",
  rownames(risultati_tabella)
)
risultati_annotati <- merge(
  risultati_tabella,
  annotazione_geni_pulita,
  by = "ENSEMBL",
  all.x = TRUE
)

dim(risultati_annotati)
sum(!is.na(risultati_annotati$SYMBOL))
head(risultati_annotati)
#ora i geni hanno anche il nome

#CONTROLLO QUANTI GENI SONO SIGNIFICAMENTE DIFFERENZIALI E QUANTI AUMEN/DIMIN
sum(risultati_annotati$padj < 0.05, na.rm = TRUE)

sum(
  risultati_annotati$padj < 0.05 &
    risultati_annotati$log2FoldChange > 0,
  na.rm = TRUE
)

sum(
  risultati_annotati$padj < 0.05 &
    risultati_annotati$log2FoldChange < 0,
  na.rm = TRUE
)
# Geni differenzialmente espressi 13711
# Aumentati nel tumore 6731
# Diminuiti nel tumore 6980

#Selezione i geni significati e salvo in una tabella
geni_significativi <- risultati_annotati[
  !is.na(risultati_annotati$padj) &
    risultati_annotati$padj < 0.05,
]

geni_significativi <- geni_significativi[
  order(geni_significativi$padj),
]

dim(geni_significativi)

head(geni_significativi, 10)

#salvo tabella
write.csv(
  geni_significativi,
  "results/tables/geni_differenzialmente_espressi.csv",
  row.names = FALSE
)

#===============================================================================

# 8. Visualizazione e interpretazione biologica

#===============================================================================

#Volcano plot

# creo copia dei risultati e calcolo significatività in scala logaritmica
volcano_data <- risultati_annotati

volcano_data <- volcano_data[
  !is.na(volcano_data$padj) &
    !is.na(volcano_data$log2FoldChange),
]

volcano_data$significativita <- -log10(
  volcano_data$padj
)

dim(volcano_data)
summary(volcano_data$significativita)

head(volcano_data[, c(
  "SYMBOL",
  "log2FoldChange",
  "padj",
  "significativita"
)])
# cosi piu un punto è in alto piu sarà significativo
# nella significatività compare infinito perche padj=0 per arrotondamento

#Sostituisco quindi gli infiniti con un valore massimo finito per non perderli
volcano_data$significativita[
  is.infinite(volcano_data$significativita)
] <- max(
  volcano_data$significativita[
    is.finite(volcano_data$significativita)
  ]
)

#Creo categoria di ogni gene
volcano_data$categoria <- "Non significativo"

volcano_data$categoria[
  volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange > 0
] <- "Aumentato"

volcano_data$categoria[
  volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange < 0
] <- "Diminuito"

#controllo categorie
table(volcano_data$categoria) 
#Aumentato 6731; Diminuito 6980; Non significativo 3526

#Creazione del volcano plot
volcano_plot <- ggplot(
  volcano_data,
  aes(
    x = log2FoldChange,
    y = significativita,
    color = categoria
  )
) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(
    values = c(
      "Aumentato" = "red",
      "Diminuito" = "blue",
      "Non significativo" = "grey"
    )
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +
  labs(
    title = "Espressione differenziale dei geni - TCGA-BRCA",
    x = "Log2 Fold Change",
    y = "-Log10 adjusted p-value",
    color = "Categoria"
  ) +
  theme_minimal()

print(volcano_plot)

#SAlvo in HD
ggsave(
  "results/plots/volcano_plot_TCGA_BRCA.png",
  plot = volcano_plot,
  width = 10,
  height = 8,
  dpi = 300
)

#Preparazione della PCA: permette di verificare se campioni tumorali e normali
# hanno profili di espressione globalmente differenti e se si raggruppano

#Analisi componenti principali (PCA)
vsd <- vst(dds, blind = FALSE)
dim(assay(vsd))

pca_plot <- plotPCA(
  vsd,
  intgroup = "condition"
)

print(pca_plot)

#salvo in HD
ggsave(
  "results/plots/PCA_TCGA_BRCA.png",
  plot = pca_plot,
  width = 10,
  height = 8,
  dpi = 300
)

#Matrice delle distanze tra campioni
distanze_campioni <- dist(t(assay(vsd)))

matrice_distanze <- as.matrix(distanze_campioni)

heatmap(
  matrice_distanze,
  symm = TRUE,
  main = "Distanze tra campioni - TCGA-BRCA"
)

#MAtrice distanze con annotazione dei gruppi
condizioni <- as.character(metadati_appaiati$condition)

# Colori associati alle condizioni
colori_condizioni <- ifelse(
  condizioni == "Normal",
  "steelblue",
  "tomato"
)

# Controllo dell'ordine dei campioni
stopifnot(
  identical(colnames(matrice_distanze), rownames(metadati_appaiati))
)

# Heatmap con annotazione laterale e superiore
heatmap(
  matrice_distanze,
  symm = TRUE,
  RowSideColors = colori_condizioni,
  ColSideColors = colori_condizioni,
  main = "Distanze tra campioni - TCGA-BRCA",
  margins = c(8, 8)
)

legend(
  "topright",
  legend = c("Normal", "Tumor"),
  fill = c("steelblue", "tomato"),
  title = "Condizione"
)

#Diagnostica delle dispersioni
plotDispEsts(dds)
#la dispersione tende a diminuire all aumentare dell espressione
#la nuvola di punti segue abbastanza bene la tendenza generale
#alcuni geni hanno dispersioni elevate

#MA plot
plotMA(
  risultati_DE,
  alpha = 0.05,
  main = "MA plot - TCGA-BRCA",
  ylim = c(-5, 5)
)
#questo mette in relazione espressione media geni con il loro log2f old change

#Salvo MA plot
png(
  "results/plots/MA_plot_TCGA_BRCA.png",
  width = 3000,
  height = 2400,
  res = 300
)

plotMA(
  risultati_DE,
  alpha = 0.05,
  main = "MA plot - TCGA-BRCA",
  ylim = c(-5, 5)
)

dev.off()

# Verifica delle condizioni
levels(metadati_appaiati$condition)

# Verifica del modello
design(dds)

# Verifica dei coefficienti stimati
resultsNames(dds)
#log2FC positivo = gene piu espresso nel tumore 
#log2FC negativo = gene meno espresso nel tumore

#Controllo il 90 geni convergenti lasciati in disparte prima
table(mcols(dds)$betaConv)
sum(!mcols(dds)$betaConv)

#identifico i 90 geni
geni_non_convergenti <- rownames(dds)[
  !mcols(dds)$betaConv
]

length(geni_non_convergenti)

head(geni_non_convergenti, 20)

summary(mcols(dds)$betaConv)

#controllo se i 90 geni influenzano i risultati differenziali
risultati_non_convergenti <- as.data.frame(
  risultati_DE[geni_non_convergenti, ]
)

summary(risultati_non_convergenti$baseMean)

summary(risultati_non_convergenti$log2FoldChange)

sum(is.na(risultati_non_convergenti$pvalue))

sum(is.na(risultati_non_convergenti$padj))

table(
  risultati_non_convergenti$padj < 0.05,
  useNA = "ifany"
)

#verifico che i 90 geni hanno statistiche disponibili
sum(is.na(risultati_non_convergenti$pvalue))

sum(is.na(risultati_non_convergenti$padj))

risultati_convergenti <- risultati_DE[
  mcols(dds)$betaConv,
]

sum(!is.na(risultati_convergenti$padj) &
      risultati_convergenti$padj < 0.05)

sum(mcols(dds)$betaConv)
# Nota sulla convergenza del modello:
# Su 17.237 geni analizzati, 17.147 (99,48%)
# hanno raggiunto la convergenza nella stima dei coefficienti.
# Per 90 geni (0,52%) la convergenza non è stata raggiunta.
# Di questi 90 geni, 70 presentavano padj < 0,05
# e 20 non risultavano significativi.
# I geni non convergenti sono stati mantenuti nei risultati
# originali, ma esclusi dall'interpretazione biologica
# principale per prudenza.

# PATHWAY ENRICHMENT

#Preparazione del pacchetto
requireNamespace("clusterProfiler", quietly = TRUE)

#Preparazione dei geni per pathway enrichment

# Geni significativi con convergenza riuscita
geni_significativi_GO <- rownames(risultati_convergenti)[
  !is.na(risultati_convergenti$padj) &
    risultati_convergenti$padj < 0.05
]

# Universo di riferimento: tutti i geni convergenti
geni_universo_GO <- rownames(risultati_convergenti)

# Rimozione dei suffissi di versione Ensembl
geni_significativi_GO <- sub("\\..*", "", geni_significativi_GO)
geni_universo_GO <- sub("\\..*", "", geni_universo_GO)

# Controllo delle dimensioni
length(geni_significativi_GO)
length(geni_universo_GO)

#GO enrichment - Biological Process

library(clusterProfiler)
library(org.Hs.eg.db)

risultati_GO_BP <- enrichGO(
  gene = unique(geni_significativi_GO),
  universe = unique(geni_universo_GO),
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

# Visualizzazione dei primi risultati

head(as.data.frame(risultati_GO_BP), 10)

#controllo che id ensembl siano riconosciuti
sum(unique(geni_significativi_GO) %in%
      AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENSEMBL"))

sum(unique(geni_universo_GO) %in%
      AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENSEMBL"))

risultati_GO_test <- enrichGO(
  gene = unique(geni_significativi_GO),
  universe = unique(geni_universo_GO),
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1
)

nrow(as.data.frame(risultati_GO_test))

#quanti processi biologici rimangono significativi dopo correzione statistica
risultati_GO_significativi <- subset(
  as.data.frame(risultati_GO_test),
  p.adjust < 0.05
)

nrow(risultati_GO_significativi)
# Conclusione GO Biological Process:
# Sono stati identificati 5.630 termini GO candidati.
# Nessun termine ha mantenuto la significatività
# statistica dopo correzione per test multipli
# (FDR < 0.05).
# Pertanto non sono stati identificati processi
# biologici significativamente arricchiti.


#INTERPRETAZIONE E LIMITI DELL ANALISI

# L'analisi differenziale ha identificato 13.641 geni
# significativamente espressi tra tessuto tumorale
# e tessuto normale, tra quelli con convergenza riuscita.
#
# La PCA ha mostrato una separazione evidente tra
# i campioni tumorali e quelli normali.
#
# I grafici di diagnostica hanno permesso di esaminare
# la distribuzione dell'espressione e la variabilità
# dei campioni.
#
# L'analisi GO Biological Process non ha identificato
# termini significativamente arricchiti dopo correzione
# per test multipli (FDR < 0.05).
#
# Limiti:
# - 90 geni non hanno raggiunto la convergenza.
# - Alcuni campioni mostrano profili di espressione distanti.
# - La selezione dei campioni tumorali è stata effettuata
#   scegliendo quello con il maggior numero totale di counts.


#===============================================================================

# 9. Documentazione e pubblicazione progetto

#===============================================================================

#Organizzazare e documentare l analisi RNA-seq TCGA-BRCA per la pubblicazione 
# su GitHub

