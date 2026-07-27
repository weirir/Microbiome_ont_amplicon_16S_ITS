################################################################################
# ITS LEfSe Analysis  ▸ v3 (Normal=40 / Diseased=38, n=78)
# LDA >= 3.0 | Genus italic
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
BASE_DIR   <- file.path(BASE, "minimap2_ITS_analysis")
TABLE_PATH <- file.path(BASE, "sample_rename_output/ITS_genus_abundance_table_renamed.tsv")
TAX_MAP    <- file.path(BASE_DIR, "ref_cache/unite_taxonomy_map.tsv")
OUTPUT_DIR <- file.path(BASE_DIR, "figures/LEfSe")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

COL_NORMAL <- "#87CEEB"; COL_DISEASED <- "#E84040"
GROUP_COLORS <- c("Normal"=COL_NORMAL,"Diseased"=COL_DISEASED)
LDA_CUTOFF <- 4.0; KW_CUTOFF <- 0.05; WILCOXON_CUTOFF <- 0.05

cat("[STEP 1] 데이터 로드 중...\n")
otu_raw <- ceiling(read.table(TABLE_PATH, sep="\t", header=TRUE, row.names=1, check.names=FALSE))
exclude_terms <- c("Unassigned","Unmapped","unassigned","uncultured","metagenome")
otu_raw <- otu_raw[!rownames(otu_raw) %in% exclude_terms &
                   !grepl("Incertae_sedis|unclassified",rownames(otu_raw),ignore.case=TRUE),]
cat(sprintf("OTU table: %d genus × %d samples\n", nrow(otu_raw), ncol(otu_raw)))

cat("[STEP 1-2] Taxonomy lineage 추출 중...\n")
tax_map_raw <- read.table(TAX_MAP, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE)
genus_lineage <- tax_map_raw %>%
  filter(genus!="Unassigned", genus!="", !is.na(genus)) %>%
  filter(!grepl("Incertae_sedis|unclassified",genus,ignore.case=TRUE)) %>%
  group_by(genus) %>% mutate(n=n()) %>%
  group_by(genus,phylum) %>% slice(1) %>% ungroup() %>%
  group_by(genus) %>% slice_max(n,n=1,with_ties=FALSE) %>% ungroup() %>%
  dplyr::select(genus,kingdom,phylum,class,order,family)

common_genus <- intersect(rownames(otu_raw), genus_lineage$genus)
otu_filt <- otu_raw[common_genus,]
tax_filt <- genus_lineage %>%
  filter(genus %in% common_genus) %>%
  column_to_rownames("genus") %>%
  mutate(Genus=rownames(.)) %>%
  dplyr::select(Kingdom=kingdom,Phylum=phylum,Class=class,Order=order,Family=family,Genus)
tax_filt[is.na(tax_filt)|tax_filt==""] <- "Unknown"
tax_filt <- as.data.frame(tax_filt)

sample_meta <- data.frame(
  SampleID=colnames(otu_filt),
  Group=factor(case_when(
    grepl("^Normal_",   colnames(otu_filt)) ~ "Normal",
    grepl("^Diseased_", colnames(otu_filt)) ~ "Diseased",
    TRUE ~ "Unknown"
  ), levels=c("Normal","Diseased")),
  row.names=colnames(otu_filt), stringsAsFactors=FALSE
)
cat(sprintf("  Normal: %d / Diseased: %d\n",
            sum(sample_meta$Group=="Normal"),sum(sample_meta$Group=="Diseased")))

ps <- phyloseq(otu_table(as.matrix(otu_filt), taxa_are_rows=TRUE),
               tax_table(as.matrix(tax_filt)), sample_data(sample_meta))

cat("[STEP 2] LEfSe 실행 중...\n")
set.seed(42)
lefse_res <- tryCatch(
  run_lefse(ps, group="Group", norm="CPM", taxa_rank="Genus",
            kw_cutoff=KW_CUTOFF, wilcoxon_cutoff=WILCOXON_CUTOFF,
            lda_cutoff=LDA_CUTOFF, multigrp_strat=FALSE,
            bootstrap_n=30, bootstrap_fraction=2/3),
  error=function(e) { cat(paste0("⚠️ 오류: ",e$message,"\n")); NULL }
)
if (is.null(lefse_res) || is.null(tryCatch(lefse_res@marker_table, error=function(e) NULL)) ||
    nrow(tryCatch(lefse_res@marker_table, error=function(e) data.frame()))==0)
  stop("유의한 marker 없음.")

marker_df <- data.frame(lefse_res@marker_table, stringsAsFactors=FALSE)
marker_df$ef_lda <- as.numeric(marker_df$ef_lda)
marker_df$pvalue <- as.numeric(marker_df$pvalue)
cat(sprintf("  marker: %d개 (Normal: %d, Diseased: %d)\n",
            nrow(marker_df),sum(marker_df$enrich_group=="Normal"),
            sum(marker_df$enrich_group=="Diseased")))

write.csv(marker_df, file.path(OUTPUT_DIR,"ITS_LEfSe_markers.csv"), row.names=FALSE)

cat("[STEP 3] LDA bar plot...\n")
plot_df <- marker_df %>%
  mutate(lda_signed=ifelse(enrich_group=="Diseased",ef_lda,-ef_lda),
         feature=factor(feature,levels=feature[order(lda_signed)]))
max_lda <- max(abs(plot_df$lda_signed),na.rm=TRUE)
x_limit <- ceiling(max_lda*1.1)

p_lda <- ggplot(plot_df, aes(x=lda_signed, y=feature, fill=enrich_group)) +
  geom_bar(stat="identity", width=0.75) +
  geom_vline(xintercept=0, color="grey30", linewidth=0.4) +
  geom_vline(xintercept= LDA_CUTOFF, linetype="dashed", color="grey50", linewidth=0.35) +
  geom_vline(xintercept=-LDA_CUTOFF, linetype="dashed", color="grey50", linewidth=0.35) +
  scale_fill_manual(values=GROUP_COLORS, guide="none") +
  scale_x_continuous(limits=c(-x_limit, x_limit), labels=function(x) abs(x),
                     expand=expansion(mult=c(0.02, 0.02))) +
  annotate("text", x=-x_limit*0.92, y=nrow(plot_df)+1.2,
           label="◄ Normal", color=COL_NORMAL, fontface="bold",
           size=28, hjust=0, family=BASE_FONT) +
  annotate("text", x= x_limit*0.92, y=nrow(plot_df)+1.2,
           label="Diseased ►", color=COL_DISEASED, fontface="bold",
           size=28, hjust=1, family=BASE_FONT) +
  labs(title="ITS LEfSe — LDA Score",
       subtitle=sprintf("LDA ≥ %.1f | KW p < %.2f | Wilcoxon p < %.2f",
                        LDA_CUTOFF, KW_CUTOFF, WILCOXON_CUTOFF),
       x="LDA Score (log10)", y=NULL) +
  coord_cartesian(ylim=c(0.5, nrow(plot_df)+2), clip="off") +
  theme_classic(base_size=80, base_family=BASE_FONT) +
  theme(plot.title=element_text(face="bold", size=104, hjust=0.5),
        plot.subtitle=element_text(size=68, hjust=0.5, color="grey40"),
        axis.text.y=element_text(face="italic", size=64),
        axis.text.x=element_text(size=72),
        legend.position="none",
        panel.grid.major.x=element_line(color="grey92", linewidth=0.3),
        plot.margin=margin(10, 15, 10, 15))


bar_h <- max(7,nrow(plot_df)*0.45+2)
cairo_pdf(file.path(OUTPUT_DIR,"ITS_LEfSe_LDA_bar.pdf"),width=10,height=bar_h)
print(p_lda); dev.off()
ggsave(file.path(OUTPUT_DIR,"ITS_LEfSe_LDA_bar.png"), p_lda,
       width=10, height=bar_h, dpi=300)
cat("  LDA bar 저장 완료\n")

cat("[STEP 4] Cladogram...\n")
options(expressions=50000)
marker_genus <- unique(marker_df$feature)
ps_clado <- prune_taxa(taxa_names(ps) %in% marker_genus, ps)
set.seed(42)
lefse_clado <- tryCatch(
  run_lefse(ps_clado,group="Group",norm="CPM",taxa_rank="all",
            kw_cutoff=KW_CUTOFF,wilcoxon_cutoff=WILCOXON_CUTOFF,
            lda_cutoff=LDA_CUTOFF,multigrp_strat=FALSE,
            bootstrap_n=30,bootstrap_fraction=2/3),
  error=function(e) { cat(paste0("⚠️ Cladogram 오류: ",e$message,"\n")); NULL }
)
if (!is.null(lefse_clado)&&!is.null(tryCatch(lefse_clado@marker_table,error=function(e) NULL))&&
    nrow(tryCatch(lefse_clado@marker_table,error=function(e) data.frame()))>0) {
  clado_plot <- plot_cladogram(lefse_clado,color=GROUP_COLORS,clade_label_level=3) +
    theme(legend.position="bottom",legend.direction="horizontal",
          legend.text=element_text(size=40),legend.key.size=unit(0.4,"cm"),
          legend.margin=margin(2,2,2,2),plot.margin=margin(10,10,5,10)) +
    guides(fill=guide_legend(ncol=8,byrow=TRUE),color=guide_legend(ncol=8,byrow=TRUE))
  pdf(file.path(OUTPUT_DIR,"ITS_LEfSe_cladogram.pdf"),width=18,height=22)
  print(clado_plot); dev.off()
  png(file.path(OUTPUT_DIR,"ITS_LEfSe_cladogram.png"),width=5400,height=6600,res=300)
  print(clado_plot); dev.off()
  cat("  Cladogram 저장 완료\n")
} else cat("  ⚠️ Cladogram marker 없음\n")

cat(sprintf("\n✅ 저장 완료: %s\n",OUTPUT_DIR))
