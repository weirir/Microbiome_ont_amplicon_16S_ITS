################################################################################
# ITS Taxa Bar Plot  ▸ v3 (Normal=40 / Diseased=38, n=78)
# Top 20 Genus Horizontal Boxplot
################################################################################

options(repos=c(CRAN="https://cloud.r-project.org"))
for (pkg in c("ggplot2","tidyr","dplyr","forcats","rstatix","ggpubr","showtext"))
  { if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
    library(pkg, character.only=TRUE) }

for (fp in c(
  "/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman.ttf",
  "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf",
  "/usr/share/fonts/gnu-free/FreeSerif.ttf"
)) { if (file.exists(fp)) { font_add("times", fp); break } }
if (!"times" %in% font_families()) font_add_google("Crimson Text", "times")
showtext_auto(); BASE_FONT <- "times"

BASE       <- "/media/cbnu/8575582a-da81-4e1c-ba24-40cc4ddbf144/kmg/Pig_microbiome"
TABLE_PATH <- file.path(BASE, "sample_rename_output/ITS_genus_abundance_table_renamed.tsv")
OUTPUT_DIR <- file.path(BASE, "minimap2_ITS_analysis/figures/taxa_bar")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

COL_NORMAL <- "#87CEEB"; COL_DISEASED <- "#E84040"
GROUP_COLORS <- c("Normal"=COL_NORMAL,"Diseased"=COL_DISEASED)

cat("데이터 불러오는 중...\n")
raw <- read.table(TABLE_PATH, sep="\t", header=TRUE, row.names=1, check.names=FALSE)
col_sums <- colSums(raw)
raw_norm <- sweep(raw, 2, col_sums, FUN="/") * 100

exclude_terms <- c("Unassigned","unassigned","Unmapped","uncultured","metagenome","unknown")
long_data <- raw_norm %>%
  tibble::rownames_to_column("Genus") %>%
  pivot_longer(cols=-Genus, names_to="Sample", values_to="Abundance") %>%
  mutate(Group=factor(case_when(
    grepl("^Normal_",   Sample) ~ "Normal",
    grepl("^Diseased_", Sample) ~ "Diseased",
    TRUE ~ "Unknown"
  ), levels=c("Normal","Diseased"))) %>%
  filter(!Genus %in% exclude_terms) %>%
  filter(!grepl("Incertae_sedis|unclassified", Genus, ignore.case=TRUE))

top20 <- long_data %>%
  group_by(Genus) %>% summarise(med_abund=median(Abundance),.groups="drop") %>%
  arrange(desc(med_abund)) %>% slice_head(n=10) %>% pull(Genus)

long_top <- long_data %>%
  filter(Genus %in% top20) %>%
  group_by(Genus) %>% mutate(median_abundance=median(Abundance)) %>% ungroup() %>%
  mutate(Genus=fct_reorder(Genus, median_abundance, .desc=FALSE))

cat(sprintf("상위 20 Genus: %s\n", paste(top20, collapse=", ")))

wilcox_res <- long_top %>%
  group_by(Genus) %>%
  wilcox_test(Abundance~Group, exact=FALSE) %>%
  adjust_pvalue(method="BH") %>%
  add_significance(p.col="p.adj") %>%
  arrange(p.adj)

sig_genus <- wilcox_res %>% filter(p.adj<0.05) %>% pull(Genus)
cat(sprintf("\n유의한 Genus (FDR<0.05): %d개\n", length(sig_genus)))

p_taxa <- ggplot(long_top, aes(x=Abundance, y=Genus, fill=Group)) +
  geom_boxplot(outlier.shape=NA, position=position_dodge(width=0.75),
               linewidth=0.5, alpha=0.75) +
  geom_jitter(aes(color=Group), shape=16, size=2, alpha=0.55,
              position=position_jitterdodge(jitter.width=0.2, dodge.width=0.75)) +
  scale_fill_manual(values=GROUP_COLORS, name="Group") +
  scale_color_manual(values=GROUP_COLORS, name="Group") +
  labs(
    title    = "ITS Taxonomic Abundance by Group (Top 10 Genera)",
    subtitle = "Relative abundance (%), TSS normalized | FDR-corrected Wilcoxon test",
    x="Relative Abundance (%)", y=NULL
  ) +
  theme_classic(base_size=12, base_family=BASE_FONT) +
  theme(
    plot.title         = element_text(face="bold", size=48, hjust=0.5),
    plot.subtitle      = element_text(size=34, hjust=0.5, color="grey40"),
    axis.text.y        = element_text(face="italic", size=34),
    axis.text.x        = element_text(size=36),
    axis.title.x       = element_text(size=40),
    legend.position    = "top",
    legend.title       = element_text(face="bold", size=36),
    legend.text        = element_text(size=34),
    panel.grid.major.x = element_line(color="grey92", linewidth=0.3)
  )

if (length(sig_genus)>0) {
  max_vals <- long_top %>% group_by(Genus) %>% summarise(max_abund=max(Abundance),.groups="drop")
  sig_df   <- wilcox_res %>% filter(p.adj<0.05) %>%
    left_join(max_vals, by="Genus") %>% mutate(x_pos=max_abund*1.05)
  p_taxa <- p_taxa +
    geom_text(data=sig_df, aes(x=x_pos,y=Genus,label=p.adj.signif),
              inherit.aes=FALSE, size=14, color="grey20", hjust=0, family=BASE_FONT)
}

cairo_pdf(file.path(OUTPUT_DIR,"ITS_taxa_bar_top20.pdf"), width=12, height=11)
print(p_taxa); dev.off()
png(file.path(OUTPUT_DIR,"ITS_taxa_bar_top20.png"), width=12*300, height=11*300,
    res=300, type="cairo"); print(p_taxa); dev.off()

write.csv(wilcox_res %>% dplyr::select(Genus,group1,group2,statistic,p,p.adj,p.adj.signif),
          file.path(OUTPUT_DIR,"ITS_taxa_wilcoxon_results.csv"), row.names=FALSE)
cat(sprintf("\n저장 완료: %s\n", OUTPUT_DIR))
