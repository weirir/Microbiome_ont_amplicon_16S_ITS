################################################################################
# 16S EMU Alpha Diversity  ▸ v3 (Normal=40 / Diseased=38, n=78)
# Observed / Shannon / Simpson  (Chao1 제외)
################################################################################

options(repos=c(CRAN="https://cloud.r-project.org"))
for (pkg in c("vegan","tidyverse","rstatix","ggpubr","showtext"))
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
EMU_PATH   <- file.path(BASE, "sample_rename_output/emu-combined-species-counts_renamed.tsv")
OUTPUT_DIR <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/figures_16S/alpha_diversity")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

COL_NORMAL <- "#87CEEB"; COL_DISEASED <- "#E84040"
TAX_COLS   <- c("species","genus","family","order","class","phylum","superkingdom")

cat("데이터 불러오는 중...\n")
raw  <- read.table(EMU_PATH, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp <- setdiff(colnames(raw), TAX_COLS)
raw  <- raw[!is.na(raw$species) & raw$species != "", ]
otu  <- as.data.frame(raw[, samp], check.names=FALSE)
otu[is.na(otu)] <- 0; otu <- round(otu)
otu_t <- t(otu)
cat(sprintf("샘플: %d / Species: %d\n", nrow(otu_t), ncol(otu_t)))

metadata <- data.frame(
  SampleID = rownames(otu_t),
  Group    = factor(case_when(
    grepl("^Normal_",   rownames(otu_t)) ~ "Normal",
    grepl("^Diseased_", rownames(otu_t)) ~ "Diseased",
    TRUE ~ "Unknown"
  ), levels=c("Normal","Diseased")),
  stringsAsFactors=FALSE
)

observed <- rowSums(otu_t > 0)
shannon  <- diversity(otu_t, index="shannon")
simpson  <- diversity(otu_t, index="simpson")

diversity_df <- data.frame(
  SampleID=rownames(otu_t), Observed=observed, Shannon=shannon, Simpson=simpson
) %>%
  left_join(metadata, by="SampleID") %>%
  drop_na()

diversity_df$Group <- factor(diversity_df$Group, levels=c("Normal","Diseased"))
cat(sprintf("분석 샘플: %d\n", nrow(diversity_df)))

calc_rb_r <- function(formula, data) {
  vars <- all.vars(formula); y <- data[[vars[1]]]; grp <- data[[vars[2]]]
  groups <- levels(factor(grp)); n1 <- sum(grp==groups[1]); n2 <- sum(grp==groups[2])
  W <- wilcox.test(formula, data=data, exact=FALSE)$statistic
  r <- abs(1-(2*W)/(n1*n2))
  mag <- dplyr::case_when(r<0.1~"negligible",r<0.3~"small",r<0.5~"moderate",TRUE~"large")
  cat(sprintf("  rank-biserial |r| = %.3f (%s)\n", r, mag))
}

run_stat <- function(index) {
  formula <- as.formula(paste(index,"~ Group"))
  cat(paste0("\n[ ",index," ]\n"))
  wt <- wilcox.test(formula, data=diversity_df, exact=FALSE)
  cat(sprintf("  W=%.1f, p=%.4f%s\n", wt$statistic, wt$p.value,
              ifelse(wt$p.value<0.001," ***",ifelse(wt$p.value<0.01," **",
              ifelse(wt$p.value<0.05," *"," ns")))))
  calc_rb_r(formula, diversity_df)
}

plot_alpha <- function(index, y_label) {
  max_y <- max(diversity_df[[index]], na.rm=TRUE)
  min_y <- min(diversity_df[[index]], na.rm=TRUE)
  rng   <- max_y - min_y

  ggplot(diversity_df, aes(x=Group, y=!!sym(index), fill=Group)) +
    geom_violin(alpha=0.35, scale="width", adjust=0.8, trim=FALSE) +
    geom_boxplot(width=0.12, outlier.shape=NA, color="grey30", linewidth=0.6) +
    geom_jitter(width=0.08, size=3, alpha=0.7, color="grey25") +
    stat_compare_means(comparisons=list(c("Normal","Diseased")),
                       method="wilcox.test", label="p.signif",
                       tip.length=0.01, label.y=max_y+rng*0.05, size=16) +
    stat_compare_means(comparisons=list(c("Normal","Diseased")),
                       method="wilcox.test", label="p.format",
                       tip.length=0, label.y=max_y+rng*0.18, size=14) +
    scale_fill_manual(values=c("Normal"=COL_NORMAL,"Diseased"=COL_DISEASED), guide="none") +
    coord_cartesian(ylim=c(min_y-rng*0.03, max_y+rng*0.33)) +
    labs(x=NULL, y=y_label) +
    theme_classic(base_size=12, base_family=BASE_FONT) +
    theme(
      axis.text.x  = element_text(size=40, face="bold"),
      axis.text.y  = element_text(size=36),
      axis.title.y = element_text(size=40)
    )
}

p_obs <- plot_alpha("Observed", "Observed Species Richness")
p_sh  <- plot_alpha("Shannon",  "Shannon Diversity Index")
p_si  <- plot_alpha("Simpson",  "Simpson Index")

fig <- ggarrange(p_obs, p_sh, p_si, labels=c("A","B","C"),
                 ncol=3, nrow=1, align="hv",
                 font.label=list(size=44, family=BASE_FONT))
fig <- annotate_figure(fig,
        top=text_grob("16S Alpha Diversity — Normal vs Diseased",
                      face="bold", size=52, family=BASE_FONT))

cairo_pdf(file.path(OUTPUT_DIR,"16S_alpha_diversity_combined.pdf"), width=15, height=8)
print(fig); dev.off()
png(file.path(OUTPUT_DIR,"16S_alpha_diversity_combined.png"),
    width=15*300, height=8*300, res=300, type="cairo"); print(fig); dev.off()

for (item in list(list(p=p_obs,n="16S_alpha_Observed"),
                  list(p=p_sh, n="16S_alpha_Shannon"),
                  list(p=p_si, n="16S_alpha_Simpson"))) {
  cairo_pdf(file.path(OUTPUT_DIR,paste0(item$n,".pdf")), width=5, height=7)
  print(item$p); dev.off()
  png(file.path(OUTPUT_DIR,paste0(item$n,".png")), width=5*300, height=7*300,
      res=300, type="cairo"); print(item$p); dev.off()
}
cat(sprintf("\n저장 완료: %s\n", OUTPUT_DIR))

cat("\n====== 통계 검정 결과 ======\n")
run_stat("Observed"); run_stat("Shannon"); run_stat("Simpson")
cat("\n[ 그룹별 기술 통계 ]\n")
diversity_df %>% group_by(Group) %>%
  summarise(n=n(),
            Obs_mean=round(mean(Observed),2), Obs_sd=round(sd(Observed),2),
            Shannon_mean=round(mean(Shannon),3), Shannon_sd=round(sd(Shannon),3),
            Simpson_mean=round(mean(Simpson),3), Simpson_sd=round(sd(Simpson),3),
            .groups="drop") %>% print(width=Inf)
