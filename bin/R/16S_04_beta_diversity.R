################################################################################
# 16S EMU Beta Diversity  ▸ v3 (Normal=40 / Diseased=38, n=78)
# Bray-Curtis + JSD PCoA | PERMANOVA + PERMDISP
################################################################################

options(repos=c(CRAN="https://cloud.r-project.org"))
for (pkg in c("ggplot2","dplyr","vegan","tibble","tidyr","philentropy","patchwork","showtext"))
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
OUTPUT_DIR <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/figures_16S/beta_diversity")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

COL_NORMAL <- "#87CEEB"; COL_DISEASED <- "#E84040"
GROUP_COLORS <- c("Normal"=COL_NORMAL, "Diseased"=COL_DISEASED)
TAX_COLS <- c("species","genus","family","order","class","phylum","superkingdom")

cat("데이터 불러오는 중...\n")
raw  <- read.table(EMU_PATH, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp <- setdiff(colnames(raw), TAX_COLS)
raw  <- raw[!is.na(raw$species) & raw$species != "", ]
otu  <- as.data.frame(raw[, samp], check.names=FALSE)
otu[is.na(otu)] <- 0; otu <- round(otu)
otu_t <- t(otu)

metadata <- data.frame(
  SampleID = rownames(otu_t),
  Group    = factor(case_when(
    grepl("^Normal_",   rownames(otu_t)) ~ "Normal",
    grepl("^Diseased_", rownames(otu_t)) ~ "Diseased",
    TRUE ~ "Unknown"
  ), levels=c("Normal","Diseased")),
  row.names=rownames(otu_t), stringsAsFactors=FALSE
)
cat(sprintf("샘플: %d (Normal: %d / Diseased: %d)\n",
            nrow(metadata), sum(metadata$Group=="Normal"), sum(metadata$Group=="Diseased")))

row_sums <- rowSums(otu_t)
otu_norm <- sweep(otu_t, 1, row_sums, FUN="/")
otu_norm[is.na(otu_norm)] <- 0

ellipse_fun <- function(mean_vec, cov_mat, conf=0.95, npts=100) {
  eig <- eigen(cov_mat); chi_sq <- qchisq(conf, df=2)
  theta <- seq(0, 2*pi, length.out=npts)
  circle <- cbind(cos(theta), sin(theta))
  e_c <- t(sqrt(chi_sq)*eig$vectors %*% diag(sqrt(pmax(eig$values,0))) %*% t(circle))
  data.frame(x=mean_vec[1]+e_c[,1], y=mean_vec[2]+e_c[,2])
}

calc_ellipses <- function(pcoa_df) {
  pcoa_df %>% group_by(Group) %>%
    do({
      if (nrow(.) < 3) return(data.frame(x=NA_real_,y=NA_real_,Group=unique(.$Group)))
      tryCatch(
        ellipse_fun(colMeans(.[,c("Axis1","Axis2")]), cov(.[,c("Axis1","Axis2")])) %>%
          mutate(Group=unique(.$Group)),
        error=function(e) data.frame(x=NA_real_,y=NA_real_,Group=unique(.$Group))
      )
    }) %>% ungroup()
}

make_pcoa_plot <- function(pcoa_df, ell_df, var_exp, r2, pv, title) {
  p_text <- ifelse(pv<0.001,"p < 0.001",sprintf("p = %.3f",pv))
  annot  <- sprintf("PERMANOVA\nR\u00b2 = %.3f\n%s", r2, p_text)

  ggplot(pcoa_df, aes(x=Axis1, y=Axis2, color=Group, fill=Group)) +
    geom_polygon(data=ell_df %>% filter(!is.na(x)),
                 aes(x=x,y=y,fill=Group), inherit.aes=FALSE,
                 color="black", linetype="dashed", alpha=0.15, linewidth=0.4) +
    geom_point(size=4.5, alpha=0.85) +
    annotate("text", x=-Inf, y=Inf, hjust=-0.08, vjust=1.4,
             label=annot, size=24, color="grey20", lineheight=1.1, family=BASE_FONT) +
    scale_color_manual(values=GROUP_COLORS, name="Group") +
    scale_fill_manual(values=GROUP_COLORS, name="Group") +
    labs(title=title,
         x=paste0("Axis 1 [",var_exp[1],"%]"),
         y=paste0("Axis 2 [",var_exp[2],"%]")) +
    theme_classic(base_size=80, base_family=BASE_FONT) +
    theme(
      plot.title      = element_text(face="bold", size=96, hjust=0.5),
      legend.position = "right",
      legend.title    = element_text(face="bold", size=72),
      legend.text     = element_text(size=68),
      axis.text       = element_text(size=72),
      axis.title      = element_text(size=80)
    )
}

run_beta_stats <- function(dist_obj, group_vec, method_name) {
  cat(paste0("\n",strrep("=",50),"\n  ",method_name,"\n",strrep("=",50),"\n"))
  bd <- betadisper(dist_obj, group_vec); bd_res <- anova(bd); print(bd_res)
  disp_p <- bd_res$`Pr(>F)`[1]
  if (disp_p<0.05) cat(sprintf("⚠️  분산 동질성 위반 (p=%.4f)\n",disp_p))
  else             cat(sprintf("✅ 분산 동질성 충족 (p=%.4f)\n",disp_p))
  meta_tmp <- data.frame(Group=group_vec)
  res <- adonis2(dist_obj~Group, data=meta_tmp, permutations=999); print(res)
  cat(sprintf("→ R2=%.4f, p=%.4f%s\n", res$R2[1], res$`Pr(>F)`[1],
              ifelse(res$`Pr(>F)`[1]<0.001," ***",ifelse(res$`Pr(>F)`[1]<0.01," **",
              ifelse(res$`Pr(>F)`[1]<0.05," *"," ns")))))
  list(R2=res$R2[1], p=res$`Pr(>F)`[1])
}

cat("\n▶ Bray-Curtis...\n")
bc_dist  <- vegdist(otu_norm, method="bray")
bc_pcoa  <- cmdscale(bc_dist, eig=TRUE, k=2)
bc_var   <- round(100*abs(bc_pcoa$eig)/sum(abs(bc_pcoa$eig)),1)
bc_df    <- data.frame(SampleID=rownames(otu_norm),
                        Axis1=bc_pcoa$points[,1], Axis2=bc_pcoa$points[,2],
                        Group=metadata$Group)
bc_ell   <- calc_ellipses(bc_df)
bc_stats <- run_beta_stats(bc_dist, metadata$Group, "Bray-Curtis")
p_bc     <- make_pcoa_plot(bc_df, bc_ell, bc_var[1:2], bc_stats$R2, bc_stats$p, "Bray-Curtis PCoA")

cat("\n▶ JSD...\n")
jsd_mat  <- philentropy::distance(otu_norm, method="jensen-shannon", use.row.names=TRUE)
jsd_dist <- as.dist(jsd_mat)
jsd_pcoa <- cmdscale(jsd_dist, eig=TRUE, k=2)
jsd_var  <- round(100*abs(jsd_pcoa$eig)/sum(abs(jsd_pcoa$eig)),1)
jsd_df   <- data.frame(SampleID=rownames(otu_norm),
                        Axis1=jsd_pcoa$points[,1], Axis2=jsd_pcoa$points[,2],
                        Group=metadata$Group)
jsd_ell   <- calc_ellipses(jsd_df)
jsd_stats <- run_beta_stats(jsd_dist, metadata$Group, "JSD")
p_jsd     <- make_pcoa_plot(jsd_df, jsd_ell, jsd_var[1:2], jsd_stats$R2, jsd_stats$p, "JSD PCoA")

for (item in list(list(p=p_bc, n="16S_beta_BrayCurtis_PCoA"),
                  list(p=p_jsd,n="16S_beta_JSD_PCoA"))) {
  cairo_pdf(file.path(OUTPUT_DIR,paste0(item$n,".pdf")), width=7, height=6)
  print(item$p); dev.off()
  png(file.path(OUTPUT_DIR,paste0(item$n,".png")), width=7*300, height=6*300,
      res=300, type="cairo"); print(item$p); dev.off()
}

p_combined <- (p_bc | p_jsd) +
  plot_annotation(title="16S Beta Diversity — Normal vs Diseased",
                  theme=theme(plot.title=element_text(face="bold",size=104,hjust=0.5,
                                                       family=BASE_FONT)))
cairo_pdf(file.path(OUTPUT_DIR,"16S_beta_diversity_combined.pdf"), width=14, height=6)
print(p_combined); dev.off()
png(file.path(OUTPUT_DIR,"16S_beta_diversity_combined.png"),
    width=14*300, height=6*300, res=300, type="cairo"); print(p_combined); dev.off()

cat(sprintf("\n✅ 저장 완료: %s\n", OUTPUT_DIR))
cat(sprintf("Bray-Curtis: R2=%.4f, p=%.4f\nJSD: R2=%.4f, p=%.4f\n",
            bc_stats$R2, bc_stats$p, jsd_stats$R2, jsd_stats$p))
