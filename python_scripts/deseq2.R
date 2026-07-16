args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: deseq2.R {count data} {column data} {design} {output tsv}")
}

library('DESeq2')

cts <- as.matrix(read.csv(args[1], sep='\t', row.names=1))
coldata <- read.csv(args[2], sep='\t', row.names=1)

# check that rows of the coldata and columns of the count data are the same set
if (!(all(rownames(coldata) %in% colnames(cts)) && all(colnames(cts) %in% rownames(coldata)))) {
  stop('ERROR: column names of count data are not the same as row names of column data')
}

# make sure the order matches
cts <- cts[, rownames(coldata)]

dds <- DESeqDataSetFromMatrix(countData=cts, colData=coldata, design=formula(args[3]))

#Run the default analysis for DESeq2 and generate results table
dds <- DESeq(dds)
res <- results(dds)

write.table(as.data.frame(res), file=args[4], sep='\t')
