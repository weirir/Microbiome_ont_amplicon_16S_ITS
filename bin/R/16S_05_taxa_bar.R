################################################################################
# 16S EMU Taxa Bar Plot  ▸ v3 (Normal=40 / Diseased=38, n=78)
# Top 20 Genus Horizontal Boxplot
# ★ 원본 EMU TSV(taxonomy 포함)에서 genus 집계 후 rename 매핑 적용
# ★ fix: 원본 84개 → 제외 6개 제거 후 renamed 78개와 순서 매핑
################################################################################

options(repos=c(CRAN="https://cloud.r-project.org"))
for (pkg in c("ggplot2","tidyr","dplyr","forcats","rstatix","ggpubr","showtext", 'ggtext'))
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
EMU_RAW    <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/emu-combined-species-counts.tsv")
EMU_RENAMED<- file.path(BASE, "sample_rename_output/emu-combined-species-counts_renamed.tsv")
OUTPUT_DIR <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/figures_16S/taxa_bar")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

COL_NORMAL <- "#87CEEB"; COL_DISEASED <- "#E84040"
GROUP_COLORS <- c("Normal"=COL_NORMAL, "Diseased"=COL_DISEASED)
TAX_COLS <- c("species","genus","family","order","class","phylum","superkingdom")

# ★ 16S_06_LEfSe.R 와 동일하게 제외 샘플 명시
EXCL_ORIG <- c(
  "Diseased_16S_PF_barcode09", "Diseased_16S_PF_barcode10",
  "Diseased_16S_PF_barcode22", "Diseased_16S_PF_barcode25",
  "Diseased_16S_PF_barcode27", "Diseased_16S_PF_barcode28"
)

cat("데이터 불러오는 중...\n")
raw  <- read.table(EMU_RAW, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp_orig <- setdiff(colnames(raw), TAX_COLS)
raw  <- raw[!is.na(raw$species) & raw$species != "", ]

renamed_raw  <- read.table(EMU_RENAMED, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp_renamed <- setdiff(colnames(renamed_raw), TAX_COLS)

# 제외 샘플 제거
samp_keep <- samp_orig[!samp_orig %in% EXCL_ORIG]

cat(sprintf("원본: %d개 / 제외: %d개 / 사용: %d개 / renamed: %d개\n",
            length(samp_orig), length(EXCL_ORIG), length(samp_keep), length(samp_renamed)))

if (length(samp_keep) != length(samp_renamed))
  warning(sprintf("샘플 수 여전히 불일치: keep=%d, renamed=%d. 순서 기반 매핑 사용",
                  length(samp_keep), length(samp_renamed)))

rename_map <- setNames(samp_renamed, samp_keep[seq_along(samp_renamed)])
cat(sprintf("샘플: %d개 (원본→renamed 매핑 완료)\n", length(samp_renamed)))

# genus 집계 (제외 샘플 제거된 원본명 기준)
raw_clean <- raw[!is.na(raw$genus) & raw$genus != "" &
                   !grepl("unclassified|unknown|unidentified", raw$genus, ignore.case=TRUE), ]
samp_use  <- samp_keep[seq_along(samp_renamed)]   # 실제 사용할 원본 컬럼명
genus_count <- raw_clean %>%
  dplyr::select(all_of(c("genus", samp_use))) %>%
  group_by(genus) %>%
  summarise(across(everything(), \(x) sum(x, na.rm=TRUE)), .groups="drop")

genus_mat <- as.data.frame(genus_count[,-1])
rownames(genus_mat) <- genus_count$genus
colnames(genus_mat) <- rename_map[colnames(genus_mat)]   # renamed로 변환

col_sums   <- colSums(genus_mat)
genus_norm <- sweep(genus_mat, 2, col_sums, FUN="/") * 100

long_data <- genus_norm %>%
  tibble::rownames_to_column("Genus") %>%
  pivot_longer(cols=-Genus, names_to="Sample", values_to="Abundance") %>%
  mutate(Group = factor(case_when(
    grepl("^Normal_",   Sample) ~ "Normal",
    grepl("^Diseased_", Sample) ~ "Diseased",
    TRUE ~ "Unknown"
  ), levels=c("Normal","Diseased")))

top20 <- long_data %>%
  group_by(Genus) %>% summarise(med=median(Abundance), .groups="drop") %>%
  arrange(desc(med)) %>% slice_head(n=10) %>% pull(Genus)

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
  scale_y_discrete(labels = setNames(
  paste0("<i>", levels(long_top$Genus), "</i>"),
  levels(long_top$Genus)
)) +
  geom_boxplot(outlier.shape=NA, position=position_dodge(width=0.75),
               linewidth=0.5, alpha=0.75) +
  geom_jitter(aes(color=Group), shape=16, size=2, alpha=0.55,
              position=position_jitterdodge(jitter.width=0.2, dodge.width=0.75)) +
  scale_fill_manual(values=GROUP_COLORS, name="Group") +
  scale_color_manual(values=GROUP_COLORS, name="Group") +
  labs(
    title    = "16S Taxonomic Abundance by Group (Top 10 Genera)",
    subtitle = "Relative abundance (%), TSS normalized | FDR-corrected Wilcoxon test",
    x="Relative Abundance (%)", y=NULL
  ) +
  theme_classic(base_size=12, base_family=BASE_FONT) +
  theme(
    plot.title         = element_text(face="bold", size=48, hjust=0.5),
    plot.subtitle      = element_text(size=34, hjust=0.5, color="grey40"),
    axis.text.y = element_markdown(size=34),
    axis.text.x        = element_text(size=36),
    axis.title.x       = element_text(size=40),
    legend.position    = "top",
    legend.title       = element_text(face="bold", size=36),
    legend.text        = element_text(size=34),
    panel.grid.major.x = element_line(color="grey92", linewidth=0.3)
  )

if (length(sig_genus) > 0) {
  max_vals <- long_top %>% group_by(Genus) %>% summarise(max_abund=max(Abundance), .groups="drop")
  sig_df   <- wilcox_res %>% filter(p.adj<0.05) %>%
    left_join(max_vals, by="Genus") %>% mutate(x_pos=max_abund*1.05)
  p_taxa <- p_taxa +
    geom_text(data=sig_df, aes(x=x_pos, y=Genus, label=p.adj.signif),
              inherit.aes=FALSE, size=14, color="grey20", hjust=0, family=BASE_FONT)
}

cairo_pdf(file.path(OUTPUT_DIR,"16S_taxa_bar_top20.pdf"), width=12, height=11)
print(p_taxa); dev.off()
png(file.path(OUTPUT_DIR,"16S_taxa_bar_top20.png"), width=12*300, height=11*300,
    res=300, type="cairo"); print(p_taxa); dev.off()

write.csv(wilcox_res %>% dplyr::select(Genus,group1,group2,statistic,p,p.adj,p.adj.signif),
          file.path(OUTPUT_DIR,"16S_taxa_wilcoxon_results.csv"), row.names=FALSE)
cat(sprintf("\n저장 완료: %s\n", OUTPUT_DIR))
