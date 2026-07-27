################################################################################
# 16S EMU Rarefaction Curve  ▸ v3 (Normal=40 / Diseased=38, n=78)
# - 개별 샘플 라인만 (그룹 mean 라인 없음)
# - plateau check 엑셀/CSV 출력
################################################################################

options(repos=c(CRAN="https://cloud.r-project.org"))
for (pkg in c("vegan","ggplot2","dplyr","tidyr","showtext"))
  { if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
    library(pkg, character.only=TRUE) }

USE_XLSX <- requireNamespace("openxlsx", quietly=TRUE)
if (USE_XLSX) library(openxlsx)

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
EXCEL_OUT  <- file.path(BASE, "sample_rename_output/16S_plateau_check_v3.xlsx")
CSV_OUT    <- file.path(BASE, "sample_rename_output/16S_plateau_check_v3.csv")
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

si <- data.frame(
  sample = rownames(otu_t),
  group  = case_when(
    grepl("^Normal_",   rownames(otu_t)) ~ "Normal",
    grepl("^Diseased_", rownames(otu_t)) ~ "Diseased",
    TRUE ~ "Unknown"
  ),
  stringsAsFactors=FALSE
)
n_normal   <- sum(si$group=="Normal")
n_diseased <- sum(si$group=="Diseased")
cat(sprintf("샘플: %d (Normal: %d / Diseased: %d)\n", nrow(si), n_normal, n_diseased))

max_reads <- max(rowSums(otu_t))
step_size <- max(50, round(max_reads/300))
cat(sprintf("Rarefaction step: %d | 최대 depth: %d\n", step_size, max_reads))
rare_list <- vegan::rarecurve(otu_t, step=step_size, label=FALSE, tidy=FALSE)

rare_df <- do.call(rbind, lapply(seq_along(rare_list), function(i) {
  curve <- rare_list[[i]]
  data.frame(sample=si$sample[i], group=si$group[i],
             reads=as.numeric(gsub("N","",names(curve))),
             richness=as.numeric(curve), stringsAsFactors=FALSE)
}))

common_x <- seq(0, max_reads, by=step_size)
rare_interp <- do.call(rbind, lapply(unique(rare_df$sample), function(s) {
  sub <- rare_df[rare_df$sample==s, ]
  f   <- approxfun(sub$reads, sub$richness, rule=2)
  x   <- common_x[common_x <= max(sub$reads)]
  data.frame(sample=s, group=sub$group[1], reads=x, richness=f(x), stringsAsFactors=FALSE)
}))

# plateau 판정
plateau_df <- do.call(rbind, lapply(unique(rare_df$sample), function(s) {
  sub    <- rare_df[rare_df$sample==s, ]
  grp    <- sub$group[1]
  max_r  <- max(sub$reads); max_ri <- sub$richness[which.max(sub$reads)]
  cutoff <- max_r * 0.9
  tail   <- sub[sub$reads >= cutoff, ]
  if (nrow(tail) < 2) { last_slope <- NA; pf <- FALSE
  } else {
    r_s <- tail$richness[1]; r_e <- tail$richness[nrow(tail)]
    last_slope <- ifelse(r_s>0, round((r_e-r_s)/r_s*100, 2), NA)
    pf <- !is.na(last_slope) && last_slope < 1.0
  }
  data.frame(sample=s, group=grp, max_reads=max_r, max_richness=round(max_ri,1),
             last_10pct_start_reads=round(cutoff),
             last_10pct_start_richness=round(ifelse(nrow(tail)>=1,tail$richness[1],NA),1),
             last_10pct_end_richness=round(ifelse(nrow(tail)>=1,tail$richness[nrow(tail)],NA),1),
             last_increase_pct=last_slope, plateau_formed=pf, stringsAsFactors=FALSE)
}))
plateau_df <- plateau_df[order(plateau_df$group, plateau_df$sample), ]

not_p <- plateau_df[!plateau_df$plateau_formed, ]
cat(sprintf("\nPlateau 미형성: %d개\n", nrow(not_p)))
if (nrow(not_p) > 0)
  for (i in seq_len(nrow(not_p)))
    cat(sprintf("  %s | max_reads=%d | richness=%.1f | slope=%.2f%%\n",
                not_p$sample[i], not_p$max_reads[i],
                not_p$max_richness[i], not_p$last_increase_pct[i]))

if (USE_XLSX) {
  wb <- createWorkbook()
  hdr <- createStyle(fontName="Arial",fontSize=11,fontColour="white",fgFill="#1F4E79",
                     halign="center",valign="center",textDecoration="bold",border="TopBottomLeftRight")
  ns  <- createStyle(fontName="Arial",fontSize=10,fgFill="#E8F5E9",border="TopBottomLeftRight")
  ds  <- createStyle(fontName="Arial",fontSize=10,fgFill="#E3F2FD",border="TopBottomLeftRight")
  bs  <- createStyle(fontName="Arial",fontSize=10,fontColour="#C00000",fgFill="#FDECEA",
                     textDecoration="bold",border="TopBottomLeftRight")
  addWorksheet(wb,"16S_Plateau_Check")
  headers <- c("샘플명","그룹","classified reads","max richness",
               "last 10% 시작 reads","last 10% 시작 richness",
               "last 10% 끝 richness","증가율 (%)","plateau 형성")
  writeData(wb,"16S_Plateau_Check",as.data.frame(t(headers)),startRow=1,colNames=FALSE)
  addStyle(wb,"16S_Plateau_Check",hdr,rows=1,cols=1:length(headers),gridExpand=TRUE)
  cols_u <- c("sample","group","max_reads","max_richness","last_10pct_start_reads",
               "last_10pct_start_richness","last_10pct_end_richness","last_increase_pct","plateau_formed")
  for (i in seq_len(nrow(plateau_df))) {
    writeData(wb,"16S_Plateau_Check",plateau_df[i,cols_u],startRow=i+1,colNames=FALSE)
    sty <- if(!plateau_df$plateau_formed[i]) bs else if(plateau_df$group[i]=="Normal") ns else ds
    addStyle(wb,"16S_Plateau_Check",sty,rows=i+1,cols=1:length(headers),gridExpand=TRUE)
  }
  setColWidths(wb,"16S_Plateau_Check",cols=1:length(headers),
               widths=c(18,10,16,14,20,22,20,12,14))
  addWorksheet(wb,"Summary")
  writeData(wb,"Summary",data.frame(
    항목=c("전체","Normal","Diseased","plateau 형성","plateau 미형성"),
    수치=c(nrow(plateau_df),n_normal,n_diseased,
           sum(plateau_df$plateau_formed),sum(!plateau_df$plateau_formed))
  ))
  if (nrow(not_p)>0) {
    writeData(wb,"Summary",data.frame(항목="※ Plateau 미형성"),startRow=8,colNames=FALSE)
    writeData(wb,"Summary",not_p[,c("sample","group","max_reads","max_richness","last_increase_pct")],startRow=9)
  }
  saveWorkbook(wb, EXCEL_OUT, overwrite=TRUE)
  cat(sprintf("엑셀 저장: %s\n", EXCEL_OUT))
} else {
  write.csv(plateau_df, CSV_OUT, row.names=FALSE, fileEncoding="UTF-8")
  cat(sprintf("CSV 저장: %s\n", CSV_OUT))
}

p <- ggplot() +
  geom_line(data=rare_interp,
            aes(x=reads, y=richness, group=sample, color=group),
            linewidth=0.4, alpha=0.6) +
  scale_color_manual(values=c("Normal"=COL_NORMAL,"Diseased"=COL_DISEASED), name="Group") +
  scale_x_continuous(labels=scales::comma, expand=expansion(mult=c(0.01,0.03))) +
  scale_y_continuous(expand=expansion(mult=c(0.01,0.05))) +
  labs(
    title    = "16S EMU Rarefaction Curve",
    subtitle = sprintf("Normal: %d  |  Diseased: %d", n_normal, n_diseased),
    x="Number of Reads (Sampling Depth)", y="Observed Species Richness"
  ) +
  theme_classic(base_size=80, base_family=BASE_FONT) +
  theme(
    plot.title        = element_text(face="bold", size=104, hjust=0.5),
    plot.subtitle     = element_text(size=68, hjust=0.5, color="grey40"),
    axis.text         = element_text(size=72),
    axis.title        = element_text(size=80),
    legend.position.inside = c(0.88, 0.25),
    legend.background = element_rect(fill="white", color="grey80", linewidth=0.3),
    legend.title      = element_text(face="bold", size=72),
    legend.text       = element_text(size=68),
    panel.grid.major  = element_line(color="grey93", linewidth=0.3)
  )

cairo_pdf(file.path(OUTPUT_DIR,"16S_rarefaction_curve.pdf"), width=11, height=7)
print(p); dev.off()
png(file.path(OUTPUT_DIR,"16S_rarefaction_curve.png"),
    width=11*300, height=7*300, res=300, type="cairo")
print(p); dev.off()
cat(sprintf("그림 저장: %s\n", OUTPUT_DIR))
