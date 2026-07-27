################################################################################
# 16S EMU Read Count Bar Plot  ▸ v3 (Normal=40 / Diseased=38, n=78)
# Normal: #87CEEB / Diseased: #E84040
################################################################################

library(ggplot2); library(dplyr); library(showtext)

for (fp in c(
  "/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman.ttf",
  "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf",
  "/usr/share/fonts/gnu-free/FreeSerif.ttf"
)) { if (file.exists(fp)) { font_add("times", fp); break } }
if (!"times" %in% font_families()) font_add_google("Crimson Text", "times")
showtext_auto(); BASE_FONT <- "times"

BASE       <- "/media/cbnu/8575582a-da81-4e1c-ba24-40cc4ddbf144/kmg/Pig_microbiome"
EMU_PATH   <- file.path(BASE, "sample_rename_output/emu-combined-species-counts_renamed.tsv")
OUTPUT_DIR <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/figures_16S")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

COL_NORMAL <- "#87CEEB"; COL_DISEASED <- "#E84040"
TAX_COLS   <- c("species","genus","family","order","class","phylum","superkingdom")

cat("데이터 불러오는 중...\n")
raw  <- read.table(EMU_PATH, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp <- setdiff(colnames(raw), TAX_COLS)
raw  <- raw[!is.na(raw$species) & raw$species != "", ]
otu  <- as.data.frame(raw[, samp], check.names=FALSE)
otu[is.na(otu)] <- 0; otu <- round(otu)

df <- data.frame(sample=samp, reads=colSums(otu), stringsAsFactors=FALSE) %>%
  mutate(group = case_when(
    grepl("^Normal_",   sample) ~ "Normal",
    grepl("^Diseased_", sample) ~ "Diseased",
    TRUE ~ "Unknown"
  )) %>%
  arrange(reads)
df$sample <- factor(df$sample, levels=df$sample)

n_normal   <- sum(df$group == "Normal")
n_diseased <- sum(df$group == "Diseased")
cat(sprintf("샘플: %d (Normal: %d, Diseased: %d)\n", nrow(df), n_normal, n_diseased))
cat(sprintf("Read 범위: %d ~ %d\n", min(df$reads), max(df$reads)))

p <- ggplot(df, aes(x=sample, y=reads, fill=group)) +
  geom_bar(stat="identity", width=0.75, color="white", linewidth=0.2) +
  scale_fill_manual(values=c("Normal"=COL_NORMAL, "Diseased"=COL_DISEASED), name="Group") +
  scale_y_continuous(labels=scales::comma, expand=expansion(mult=c(0, 0.05))) +
  labs(
    title    = "16S EMU Read Count per Sample",
    subtitle = sprintf("Total: %d  |  Normal: %d  |  Diseased: %d",
                       nrow(df), n_normal, n_diseased),
    x="Sample", y="Estimated Read Count"
  ) +
  theme_classic(base_size=80, base_family=BASE_FONT) +
  theme(
    plot.title         = element_text(face="bold", size=104, hjust=0.5),
    plot.subtitle      = element_text(size=68, hjust=0.5, color="grey40"),
    axis.text.x        = element_text(angle=90, vjust=0.5, hjust=1, size=36),
    axis.text.y        = element_text(size=72),
    axis.title         = element_text(size=80),
    legend.position    = "top",
    legend.title       = element_text(face="bold", size=72),
    legend.text        = element_text(size=68),
    panel.grid.major.y = element_line(color="grey90", linewidth=0.3)
  )

cairo_pdf(file.path(OUTPUT_DIR, "16S_readcount_barplot.pdf"), width=24, height=7)
print(p); dev.off()
png(file.path(OUTPUT_DIR, "16S_readcount_barplot.png"),
    width=24*300, height=7*300, res=300, type="cairo")
print(p); dev.off()
cat(sprintf("저장 완료: %s\n", OUTPUT_DIR))
