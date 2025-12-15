# Import libraries used by GEO2R
library(GEOquery)
library(limma)
library(umap)
library(oligo)

library(ggplot2)
library(tidyverse)
library(EnhancedVolcano)


#this pulls GSE122063 as an ExpressionSet object
gset_122063 <- getGEO("GSE122063", GSEMatrix =TRUE, AnnotGPL=FALSE)

# GPL16699 refers to the platform it was on, according to GEO and this is what GEO2R did so I'm replicating it here
if (length(gset_122063) > 1) idx <- grep("GPL16699", attr(gset_122063, "names")) else idx <- 1
gset_122063 <- gset_122063[[idx]]

# make proper column names to match toptable 
fvarLabels(gset_122063) <- make.names(fvarLabels(gset_122063))

## Transformation: according to pData information on the expressionset 
#Data was extracted via Agilent Feature Extraction Software (v 10.7.3.1). 
# Extracted data was imported into R via limma where data was background subtracted, 
# normalized between arrays, and log2 transformed.
# Since the data has already been log2 transformed the following does not impact data; 
# but if it had not been then the follow code would have performed log2 transformations
ex <- exprs(gset_122063)
qx <- as.numeric(quantile(ex, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
          (qx[6]-qx[1] > 50 && qx[2] > 0)
if (LogC) { ex[which(ex <= 0)] <- NaN
  exprs(gset_122063) <- log2(ex) }



#Subset only VaD and controls
VaD_v_ctrl <- gset_122063[, gset_122063$`patient diagnosis:ch1` %in% c("Control","Vascular dementia")]
VaD_v_ctrl

VaD_v_ctrl$groups <- ifelse(VaD_v_ctrl$`patient diagnosis:ch1` == "Control","ctrl","VaD") #Assign VaD or control based on diagnosis
VaD_v_ctrl$groups <- factor(VaD_v_ctrl$groups)
table(VaD_v_ctrl$groups)

#boxplot of expression data
boxplot_samples <- boxplot(exprs(VaD_v_ctrl),outline=F)

#PCA of samples
#Getting sample info
sampleInfo <- pData(VaD_v_ctrl)
head(sampleInfo)

#Getting on disease group 
sampleInfo <- select(sampleInfo, groups)
pca <- prcomp(t(exprs(VaD_v_ctrl)))

## Join the PCs to the sample information
pca_samples <- cbind(sampleInfo, pca$x) %>% 
  ggplot(aes(x = PC1, y=PC2, col=groups, label=paste("",groups))) + geom_point() + geom_text_repel()

# Filtering before running limma

# Calculating median expression level
cutoff <- median(exprs(VaD_v_ctrl))

# Considering a gene "expressed" if above the cutoff ==> background noise vs signal
is_expressed <- exprs(VaD_v_ctrl) > cutoff

# Identify genes expressed in more than 4 samples because there are four replicates
keep <- rowSums(is_expressed) > 4

## check how many genes are removed / retained.
table(keep)

# keeping only genes that passed filtering, this also cuts down on the multiple test burden
# We go from 58717 genes to 35397 genes
VaD_v_ctrl.filtered <- VaD_v_ctrl[keep,]

# Setting up the design matrix 
design <- model.matrix(~ VaD_v_ctrl.filtered$groups)

# accounting for replicates using block set up
cor <- duplicateCorrelation(VaD_v_ctrl.filtered,design, block = VaD_v_ctrl.filtered$`subject id:ch1`)

cor$consensus.correlation

# Running limma
fit <-lmFit(VaD_v_ctrl.filtered, design,block = VaD_v_ctrl$`subject id:ch1`,correlation = cor$consensus.correlation )
fit <- eBayes(fit)
res_Vad_Ctrl <- topTable(fit, adjust="fdr", sort.by="B", number=250)

#This generates the full table 
full_res_VaD_ctrl <- topTable(fit, adjust="fdr", sort.by="B", number=Inf) 
res_Vad_Ctrl <- subset(res_Vad_Ctrl, select=c("ID","adj.P.Val","P.Value","t","B","logFC","SPOT_ID","GB_ACC","GENE_SYMBOL","GENE_NAME","SEQUENCE"))
head(res_Vad_Ctrl)

sig_VaD_ctrl <- full_res_VaD_ctrl  |>
  filter(adj.P.Val < 0.05) |>
  filter(abs(logFC) > 1) |>
  mutate(direction = ifelse(logFC > 0, "up", "down")) 

table(sig_VaD_ctrl$direction)

write.table(sig_VaD_ctrl, file="VaD_v_Ctrl_gse122063_significant_only.txt",sep = "\t",row.names = FALSE)
write.table(full_res_VaD_ctrl, file="VaD_v_Ctrl_gse122063_all.txt",sep = "\t",row.names = FALSE)

# Volcano Plot

keyvals <- ifelse(
    full_res_VaD_ctrl$logFC < -1, 'royalblue',
      ifelse(full_res_VaD_ctrl$logFC > 1, 'red',
        'gray'))
  keyvals[is.na(keyvals)] <- 'gray'
  names(keyvals)[keyvals == 'red'] <- 'Up'
  names(keyvals)[keyvals == 'gray'] <- 'NS'
  names(keyvals)[keyvals == 'royalblue'] <- 'Down'

base_fig <- EnhancedVolcano(full_res_VaD_ctrl,
  lab = NA,
  x = 'logFC',
  y = 'adj.P.Val',
  pCutoff = 0.05,
  legendPosition = 'right',
  title = 'VaD vs Control (GSE122063)',
  subtitle = "Differential expression",
  colCustom = keyvals)

base_fig + 
  scale_x_continuous(
    breaks = seq(-2,2,1)
  )
