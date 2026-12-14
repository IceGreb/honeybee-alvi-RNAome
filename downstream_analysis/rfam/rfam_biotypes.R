st <- data.table::fread("03_09_2025_RFAM_ST_overall_DISTR.tsv")
st$V2 <- st$V2 / sum(st$V2)

rj <- data.table::fread("04_09_2025_RFAM_RJ_overall_DISTR.tsv")
rj$V2 <- rj$V2 / sum(rj$V2)

library(ggplot2)
library(ggbreak)

extract_biotype <- function(family) {
  if (!is.character(family) || is.na(family)) return("Other")
  f <- tolower(family)
  
  if (grepl("trna", f)) return("tRNA")
  
  if (grepl("rrna", f) || grepl("^lsu ", f) || grepl("^ssu ", f) ||
      grepl("5\\.8s", f) || grepl("5 8s", f) || grepl("5s rrna", f) ||
      grepl("large subunit ribosomal rna", f) || grepl("small subunit ribosomal rna", f)) return("rRNA")
  
  if (grepl("snorna|sno rna|snord|snora|h/aca|h aca|haca-box|haca box|cd-box|cd box|c/d|c d box", f)) return("snoRNA")
  
  if (grepl("snrna|small nuclear rna", f)) return("snRNA")
  
  if (grepl("mirna|micro rna|micro-rna", f) || grepl("^mirna", f)) return("miRNA")
  
  if (grepl("scarna", f)) return("scaRNA")
  
  if (grepl("lncrna|long non coding|long noncoding|linc", f)) return("lncRNA")
  
  if (grepl("crispr", f)) return("CRISPR")
  
  if (grepl("srna", f)) return("sRNA")
  
  if (grepl("riboswitch", f)) return("riboswitch")
  if (grepl("ribozyme", f)) return("ribozyme")
  if (grepl("thermoregulator|thermosensor|rnathermometer|thermometer", f)) return("thermoregulator")
  if (grepl("antisense", f)) return("antisense")
  if (grepl("ires", f)) return("IRES")
  if (grepl("leader", f)) return("leader")
  if (grepl("frameshift", f)) return("frameshift_element")
  if (grepl("intron", f)) return("Intron")
  if (grepl("splicing|splice", f)) return("splicing")
  if (grepl("antitoxin", f)) return("antitoxin")
  if (grepl("cis reg|cis-reg|cisreg|cis regulatory", f)) return("Cis-reg")
  
  return("Other")
}

colnames(st) <- c("RFAM","Abundance","RFAM_name")
colnames(rj) <- c("RFAM","Abundance","RFAM_name")

st$biotype <- sapply(st$RFAM_name, extract_biotype)
st <- st %>% group_by(biotype) %>% summarise(sum = sum(Abundance))


rj$biotype <- sapply(rj$RFAM_name, extract_biotype)
rj <- rj %>% group_by(biotype) %>% summarise(sum = sum(Abundance))

library(scales)

ggplot(rj[rj$sum > 0.001,], aes(x = sum, y = biotype)) +
  geom_col(fill = "#2E86AB", width = 0.6) +
  scale_x_break(breaks = c(0.01, 0.1)) +
  scale_x_continuous(
    breaks = c(0, 0.005, 0.01, 0.1, 0.2, 0.3, 0.4, 0.5),
    labels = c("0%", "0.5%", "1%", "10%", "20%", "30%", "40%", "50%"),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(x = "Value (%)", y = "Sample") +
  theme_bw()


ggplot(st[st$sum > 0.005,], aes(x = sum, y = biotype,fill=biotype)) +
  geom_col(width = 0.8) +
  scale_x_break(breaks = c(0.05, 0.8)) +
  scale_x_continuous(
    breaks = c(0, 0.01, 0.02,0.03,0.04,0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
    labels = c("0%", "1%", "2%", "3%","4%","5%", "10%", "20%", "30%", "40%", "50%", "60%", "70%", "80%", "90%", "100%"),
    limits = c(0, 1),
  ) +
  labs(x = "Value (%)", y = "Sample") +
  theme_bw() +
  theme(axis.text.x.top = element_blank(),
        axis.ticks.x.top = element_blank(),legend.position = "none") + geom_text(aes(label = paste0(round(sum * 100, 2), "%")), hjust = -0.2, size = 3) + scale_fill_manual(values = base_colors) + labs(title = "Royal Jelly RFAM biotypes",y="",x="Abundance")



base_colors <- c(
  "miRNA"             = "#9467bd",
  "snRNA"             = "#2ca02c",
  "snoRNA"            = "#d62728",
  "sRNA"              = "#17becf",
  "Cis-reg"           = "#bcbd22",
  "lncRNA"            = "#8c564b",
  "CRISPR"            = "#1f77b4",
  "antisense"         = "#7f7f7f",
  "leader"            = "#ff7f0e",
  "riboswitch"        = "#2ca02c",
  "thermoregulator"   = "#ff9896",
  "ribozyme"          = "#c5b0d5",
  "IRES"              = "#aec7e8",
  "scaRNA"            = "#98df8a",
  "frameshift_element"= "#c49c94",
  "splicing"          = "#dbdb8d",
  "rRNA"              = "#974e9d",
  "antitoxin"         = "#9edae5",
  "Intron"            = "#c7c7c7",
  "tRNA"              = "#4daf4a",
  "Other"             = "#c7c7c7"
)


colnames(st) <- c("biotype","Systemic Tissue")
colnames(rj) <- c("biotype","Royal Jelly")

together <- dplyr::full_join(st,rj,by="biotype")
together <- together %>% reshape2::melt(id.vars="biotype")

ggplot(together[together$value > 0.005,],aes(x=value,y=variable,fill=biotype)) + geom_bar(stat = "identity",position = "stack") + theme_bw() + scale_fill_manual(values = base_colors) + scale_x_continuous(labels = scales::percent) + labs(x="Abundance (%)",y="",fill="Biotype")

ggsave(filename = "rfam_biotypes.pdf",height = 2,width = 4)
