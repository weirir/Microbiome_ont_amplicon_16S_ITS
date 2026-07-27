################################################################################
# 16S EMU LEfSe Analysis  ▸ v3 (Normal=40 / Diseased=38, n=78)
# LDA >= 4.0 | Species italic
# ★ 원본 EMU TSV(taxonomy 포함)에서 로드 후 제외 샘플 필터링
################################################################################

options(repos=c(CRAN="https://cloud.r-project.org"))
for (pkg in c("ggplot2","dplyr","tidyr","forcats","gtools","scales","grid",
              "tibble","patchwork","showtext"))
  { if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
    library(pkg, character.only=TRUE) }
suppressPackageStartupMessages({ library(phyloseq); library(microbiomeMarker) })

for (fp in c(
  "/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman.ttf",
  "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf",
  "/usr/share/fonts/gnu-free/FreeSerif.ttf"
)) { if (file.exists(fp)) { font_add("times", fp); break } }
if (!"times" %in% font_families()) font_add_google("Crimson Text", "times")
showtext_auto(); BASE_FONT <- "times"

BASE       <- "/media/cbnu/8575582a-da81-4e1c-ba24-40cc4ddbf144/kmg/Pig_microbiome"
# ★ 원본 EMU TSV (taxonomy 컬럼 포함)
EMU_RAW    <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/emu-combined-species-counts.tsv")
EMU_RENAMED<- file.path(BASE, "sample_rename_output/emu-combined-species-counts_renamed.tsv")
OUTPUT_DIR <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/figures_16S/LEfSe")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

COL_NORMAL <- "#87CEEB"; COL_DISEASED <- "#E84040"
GROUP_COLORS <- c("Normal"=COL_NORMAL, "Diseased"=COL_DISEASED)
TAX_COLS <- c("species","genus","family","order","class","phylum","superkingdom")
LDA_CUTOFF <- 3.0; KW_CUTOFF <- 0.05; WILCOXON_CUTOFF <- 0.05

cat("[STEP 1] 데이터 로드 중...\n")
# 원본 EMU 로드
raw  <- read.table(EMU_RAW, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp_orig <- setdiff(colnames(raw), TAX_COLS)
raw  <- raw[!is.na(raw$species) & raw$species != "", ]
raw  <- raw[!grepl("unclassified|unknown|unidentified|uncultured|metagenome",
                   raw$species, ignore.case=TRUE), ]

# renamed 샘플명 → 제외 샘플 식별
renamed_raw  <- read.table(EMU_RENAMED, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp_renamed <- setdiff(colnames(renamed_raw), TAX_COLS)

# 원본→renamed 매핑 (순서 기반)
# renamed에 없는 원본 샘플 = 제외된 샘플
# renamed의 샘플 수와 원본 비교
cat(sprintf("  원본 샘플: %d개 / renamed 샘플: %d개\n",
            length(samp_orig), length(samp_renamed)))

# 원본에서 renamed 수만큼 사용 (순서 기반으로 rename_map 구성)
# rename_samples_v3.py 기준 제외 6쌍의 원본 이름
EXCL_ORIG <- c(
  "Diseased_16S_PF_barcode09", "Diseased_16S_PF_barcode10",
  "Diseased_16S_PF_barcode22", "Diseased_16S_PF_barcode25",
  "Diseased_16S_PF_barcode27", "Diseased_16S_PF_barcode28"
)
samp_keep <- samp_orig[!samp_orig %in% EXCL_ORIG]

if (length(samp_keep) != length(samp_renamed))
  warning(sprintf("샘플 수 여전히 불일치: keep=%d, renamed=%d. 순서 기반 매핑 사용",
                  length(samp_keep), length(samp_renamed)))

rename_map <- setNames(samp_renamed, samp_keep[seq_along(samp_renamed)])

# OTU matrix (제외 샘플 제거 후 renamed)
otu_mat <- as.data.frame(raw[, samp_keep[seq_along(samp_renamed)]], check.names=FALSE)
otu_mat[is.na(otu_mat)] <- 0; otu_mat <- round(otu_mat)
colnames(otu_mat) <- samp_renamed
rownames(otu_mat) <- make.unique(as.character(raw$species))

# Taxonomy matrix
tax_mat <- data.frame(
  Kingdom=raw$superkingdom, Phylum=raw$phylum, Class=raw$class,
  Order=raw$order, Family=raw$family, Genus=raw$genus, Species=raw$species,
  row.names=rownames(otu_mat), stringsAsFactors=FALSE
)
tax_mat[is.na(tax_mat)|tax_mat==""] <- "Unknown"

sample_meta <- data.frame(
  SampleID=samp_renamed,
  Group=factor(case_when(
    grepl("^Normal_",   samp_renamed) ~ "Normal",
    grepl("^Diseased_", samp_renamed) ~ "Diseased",
    TRUE ~ "Unknown"
  ), levels=c("Normal","Diseased")),
  row.names=samp_renamed, stringsAsFactors=FALSE
)
cat(sprintf("  Normal: %d / Diseased: %d\n",
            sum(sample_meta$Group=="Normal"), sum(sample_meta$Group=="Diseased")))

ps <- phyloseq(otu_table(as.matrix(otu_mat), taxa_are_rows=TRUE),
               tax_table(as.matrix(tax_mat)),
               sample_data(sample_meta))

cat("[STEP 2] LEfSe 실행 중...\n")
set.seed(42)
lefse_res <- tryCatch(
  run_lefse(ps, group="Group", norm="CPM", taxa_rank="Species",
            kw_cutoff=KW_CUTOFF, wilcoxon_cutoff=WILCOXON_CUTOFF,
            lda_cutoff=LDA_CUTOFF, multigrp_strat=FALSE,
            bootstrap_n=30, bootstrap_fraction=2/3),
  error=function(e) { cat(paste0("⚠️ 오류: ",e$message,"\n")); NULL }
)
mt <- tryCatch(lefse_res@marker_table, error=function(e) NULL)
if (is.null(lefse_res) || is.null(mt) || nrow(mt)==0) {
  cat(sprintf("\n⚠️  LDA >= %.1f 기준 유의한 marker 없음. 정상 종료합니다.\n", LDA_CUTOFF))
  quit(save="no", status=0)
}

marker_df <- data.frame(lefse_res@marker_table, stringsAsFactors=FALSE)
marker_df$ef_lda <- as.numeric(marker_df$ef_lda)
marker_df$pvalue <- as.numeric(marker_df$pvalue)
cat(sprintf("  marker: %d개 (Normal: %d, Diseased: %d)\n",
            nrow(marker_df), sum(marker_df$enrich_group=="Normal"),
            sum(marker_df$enrich_group=="Diseased")))

write.csv(marker_df, file.path(OUTPUT_DIR,"16S_LEfSe_markers.csv"), row.names=FALSE)

cat("[STEP 3] LDA bar plot...\n")
plot_df <- marker_df %>%
  mutate(lda_signed=ifelse(enrich_group=="Diseased", ef_lda, -ef_lda),
         feature=factor(feature, levels=feature[order(lda_signed)]))

max_lda <- max(abs(plot_df$lda_signed), na.rm=TRUE)
x_limit <- ceiling(max_lda * 1.1)

p_lda <- ggplot(plot_df, aes(x=lda_signed, y=feature, fill=enrich_group)) +
  geom_bar(stat="identity", width=0.75) +
  geom_vline(xintercept=0, color="grey30", linewidth=0.4) +
  geom_vline(xintercept= LDA_CUTOFF, linetype="dashed", color="grey50", linewidth=0.35) +
  geom_vline(xintercept=-LDA_CUTOFF, linetype="dashed", color="grey50", linewidth=0.35) +
  scale_fill_manual(values=GROUP_COLORS, guide="none") +
  scale_x_continuous(limits=c(-x_limit, x_limit), labels=function(x) abs(x),
                     expand=expansion(mult=c(0.02, 0.02))) +
  # ★ Normal/Diseased 라벨: 제목-그림 사이(plot 상단 바깥)에 고정 배치
  annotate("text", x=-x_limit*0.92, y=nrow(plot_df)+1.2,
           label="◄ Normal", color=COL_NORMAL, fontface="bold",
           size=28, hjust=0, family=BASE_FONT) +
  annotate("text", x= x_limit*0.92, y=nrow(plot_df)+1.2,
           label="Diseased ►", color=COL_DISEASED, fontface="bold",
           size=28, hjust=1, family=BASE_FONT) +
  labs(
    title    = "16S LEfSe — LDA Score",
    subtitle = sprintf("LDA ≥ %.1f | KW p < %.2f | Wilcoxon p < %.2f",
                       LDA_CUTOFF, KW_CUTOFF, WILCOXON_CUTOFF),
    x="LDA Score (log10)", y=NULL
  ) +
  coord_cartesian(ylim=c(0.5, nrow(plot_df)+2), clip="off") +
  theme_classic(base_size=80, base_family=BASE_FONT) +
  theme(
    plot.title         = element_text(face="bold", size=104, hjust=0.5),
    plot.subtitle      = element_text(size=68, hjust=0.5, color="grey40"),
    axis.text.y        = element_text(face="italic", size=64),
    axis.text.x        = element_text(size=72),
    legend.position    = "none",
    panel.grid.major.x = element_line(color="grey92", linewidth=0.3),
    plot.margin        = margin(10, 15, 10, 15)
  )


bar_h <- max(7, nrow(plot_df)*0.45+2)
cairo_pdf(file.path(OUTPUT_DIR,"16S_LEfSe_LDA_bar.pdf"), width=10, height=bar_h)
print(p_lda); dev.off()
# ★ limitsize 제거 (base png()에 없는 인수)
png(file.path(OUTPUT_DIR,"16S_LEfSe_LDA_bar.png"), width=10*300,
    height=min(bar_h*300, 32767L), res=300, type="cairo")
print(p_lda); dev.off()
cat("  LDA bar 저장 완료\n")

cat("[STEP 4] Cladogram...\n")
options(expressions=50000)
marker_species <- unique(marker_df$feature)
ps_clado <- prune_taxa(taxa_names(ps) %in% marker_species, ps)

set.seed(42)
lefse_clado <- tryCatch(
  run_lefse(ps_clado, group="Group", norm="CPM", taxa_rank="all",
            kw_cutoff=KW_CUTOFF, wilcoxon_cutoff=WILCOXON_CUTOFF,
            lda_cutoff=LDA_CUTOFF, multigrp_strat=FALSE,
            bootstrap_n=30, bootstrap_fraction=2/3),
  error=function(e) { cat(paste0("⚠️ Cladogram 오류: ",e$message,"\n")); NULL }
)
mt_c <- tryCatch(lefse_clado@marker_table, error=function(e) NULL)
if (!is.null(lefse_clado) && !is.null(mt_c) && nrow(mt_c)>0) {
  clado_plot <- plot_cladogram(lefse_clado, color=GROUP_COLORS, clade_label_level=3) +
    theme(legend.position="bottom", legend.direction="horizontal",
          legend.text=element_text(size=40), legend.key.size=unit(0.4,"cm"),
          legend.margin=margin(2,2,2,2), plot.margin=margin(10,10,5,10)) +
    guides(fill=guide_legend(ncol=8,byrow=TRUE), color=guide_legend(ncol=8,byrow=TRUE))
  pdf(file.path(OUTPUT_DIR,"16S_LEfSe_cladogram.pdf"), width=18, height=22)
  print(clado_plot); dev.off()
  png(file.path(OUTPUT_DIR,"16S_LEfSe_cladogram.png"), width=5400, height=6600, res=300)
  print(clado_plot); dev.off()
  cat("  Cladogram 저장 완료\n")
} else cat("  ⚠️ Cladogram marker 없음\n")

cat(sprintf("\n✅ 저장 완료: %s\n", OUTPUT_DIR))
