library(readr)

df <- read.delim("data/DEG_data_lung_V3.tsv")
cols <- colnames(df)

cols
summary(df)
