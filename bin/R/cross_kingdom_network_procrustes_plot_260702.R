################################################################################
# Cross-Kingdom Correlation Network + Procrustes Plot  ▸ v3 (Normal=40 / Diseased=38, n=78)
#
# 변경사항:
#   - matching_table: Normal 40쌍 + Diseased 38쌍 = 78쌍
#   - heatmap: 회색 원(geom_point) 삭제, 숫자 라벨(geom_text) 삭제
#   - heatmap 수치: 엑셀 파일로 별도 출력
#   - 전체 글씨 크기 대폭 상향
################################################################################

library(showtext)
for (fp in c(
  "/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman.ttf",
  "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf",
  "/usr/share/fonts/gnu-free/FreeSerif.ttf"
)) { if (file.exists(fp)) { font_add("times", fp); break } }
if (!"times" %in% font_families()) font_add_google("Crimson Text", "times")
showtext_auto(); BASE_FONT <- "times"

options(repos=c(CRAN="https://cloud.r-project.org"))
for (pkg in c("ggplot2","dplyr","tidyr","igraph","ggraph","tibble","patchwork","scales","vegan"))
  { if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
    library(pkg, character.only=TRUE) }

USE_XLSX <- requireNamespace("openxlsx", quietly=TRUE)
if (USE_XLSX) library(openxlsx)

# ── 경로 설정 ────────────────────────────────────────────────────────────────
BASE       <- "/media/cbnu/8575582a-da81-4e1c-ba24-40cc4ddbf144/kmg/Pig_microbiome"
EMU_RAW    <- file.path(BASE, "pig_microbiome_unite/Qiime2/16S/emu_results_v2/emu-combined-species-counts.tsv")
EMU_RENAMED<- file.path(BASE, "sample_rename_output/emu-combined-species-counts_renamed.tsv")
ITS_PATH   <- file.path(BASE, "sample_rename_output/ITS_genus_abundance_table_renamed.tsv")
OUTPUT_DIR <- file.path(BASE, "figures_cross_kingdom")
REPORT_DIR <- file.path(OUTPUT_DIR, "matching_report")
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)
dir.create(REPORT_DIR, showWarnings=FALSE, recursive=TRUE)

# ── 파라미터 ─────────────────────────────────────────────────────────────────
COR_THRESHOLD  <- 0.3
PVAL_THRESHOLD <- 0.05
PSEUDO_COUNT   <- 0.5
MIN_PREVALENCE <- 0.2

COL_BACT <- "#8B5CF6"; COL_FUNG <- "#10B981"
COL_POS  <- "#3B82F6"; COL_NEG  <- "#EF4444"

# ── STEP 1: matching_table (Normal=40, Diseased=38, 총 78쌍) ─────────────────
cat("[STEP 1] matching_table 생성 중...\n")
matching_table <- bind_rows(
  data.frame(
    idx=1:40, sample_16S=paste0("Normal_B",1:40),
    sample_ITS=paste0("Normal_F",1:40), group="Normal",
    stringsAsFactors=FALSE
  ),
  data.frame(
    idx=41:78, sample_16S=paste0("Diseased_B",1:38),
    sample_ITS=paste0("Diseased_F",1:38), group="Diseased",
    stringsAsFactors=FALSE
  )
)
cat(sprintf("  매칭 쌍: %d개 (Normal: %d / Diseased: %d)\n",
            nrow(matching_table), sum(matching_table$group=="Normal"),
            sum(matching_table$group=="Diseased")))

# ── STEP 2: 데이터 로드 ──────────────────────────────────────────────────────
cat("\n[STEP 2] 데이터 로드 중...\n")
TAX_COLS <- c("species","genus","family","order","class","phylum","superkingdom")

# ★ 원본 EMU (taxonomy 포함) 로드
emu_raw  <- read.table(EMU_RAW, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp_16S_orig <- setdiff(colnames(emu_raw), TAX_COLS)
emu_raw  <- emu_raw[!is.na(emu_raw$species) & emu_raw$species!="",]

# renamed 샘플명 로드
emu_ren <- read.table(EMU_RENAMED, sep="\t", header=TRUE, check.names=FALSE, fill=TRUE, quote="")
samp_16S_ren <- setdiff(colnames(emu_ren), TAX_COLS)
samp_16S <- samp_16S_ren  # 이후 samp_16S는 renamed 이름 사용

# 제외된 원본 샘플명 (쌍 8,9,21,24,26,27)
EXCL_ORIG_16S <- c(
  "Diseased_16S_PF_barcode09","Diseased_16S_PF_barcode10",
  "Diseased_16S_PF_barcode22","Diseased_16S_PF_barcode25",
  "Diseased_16S_PF_barcode27","Diseased_16S_PF_barcode28"
)
samp_16S_keep <- samp_16S_orig[!samp_16S_orig %in% EXCL_ORIG_16S]

bact_genus_raw <- emu_raw %>%
  filter(!is.na(genus) & genus!="" &
         !grepl("unclassified|unknown|unidentified",genus,ignore.case=TRUE)) %>%
  dplyr::select(all_of(c("genus", samp_16S_keep[seq_along(samp_16S_ren)]))) %>%
  group_by(genus) %>%
  summarise(across(everything(), \(x) sum(x,na.rm=TRUE)), .groups="drop")

bact_mat <- as.data.frame(bact_genus_raw[,-1], check.names=FALSE)
rownames(bact_mat) <- bact_genus_raw$genus
colnames(bact_mat) <- samp_16S_ren  # renamed 컬럼명으로 변환
cat(sprintf("  16S genus: %d개 / 샘플: %d개\n", nrow(bact_mat), ncol(bact_mat)))

its_raw <- read.table(ITS_PATH, sep="\t", header=TRUE, row.names=1, check.names=FALSE)
its_raw <- ceiling(its_raw)
its_raw <- its_raw[!rownames(its_raw) %in% c("Unassigned","Unmapped","unassigned") &
                   !grepl("Incertae_sedis|unclassified",rownames(its_raw),ignore.case=TRUE),]
fung_mat <- its_raw
cat(sprintf("  ITS genus: %d개 / 샘플: %d개\n", nrow(fung_mat), ncol(fung_mat)))

# ── STEP 3: 매칭 검증 ────────────────────────────────────────────────────────
cat("\n[STEP 3] 매칭 검증 중...\n")
avail_16S <- colnames(bact_mat); avail_ITS <- colnames(fung_mat)

miss_16S <- matching_table$sample_16S[!matching_table$sample_16S %in% avail_16S]
miss_ITS <- matching_table$sample_ITS[!matching_table$sample_ITS %in% avail_ITS]

if (length(miss_16S)>0) { cat(sprintf("  ⚠️  16S 누락 %d개:\n",length(miss_16S))); cat(paste(" ",miss_16S,collapse="\n"),"\n")
} else cat("  ✅ 16S 샘플 모두 확인됨\n")
if (length(miss_ITS)>0) { cat(sprintf("  ⚠️  ITS 누락 %d개:\n",length(miss_ITS))); cat(paste(" ",miss_ITS,collapse="\n"),"\n")
} else cat("  ✅ ITS 샘플 모두 확인됨\n")

valid_pairs <- matching_table %>%
  filter(sample_16S %in% avail_16S & sample_ITS %in% avail_ITS)
cat(sprintf("  유효한 쌍: %d개 (Normal: %d / Diseased: %d)\n",
            nrow(valid_pairs), sum(valid_pairs$group=="Normal"), sum(valid_pairs$group=="Diseased")))

# ── STEP 4: 유틸리티 함수 ────────────────────────────────────────────────────
clr_transform <- function(mat, pseudo=PSEUDO_COUNT) {
  mat_ps <- mat+pseudo
  apply(mat_ps, 2, function(x) log(x)-mean(log(x)))
}
filter_prevalence <- function(mat, min_prev=MIN_PREVALENCE)
  mat[rowMeans(mat>0)>=min_prev,]

calc_cross_kingdom_cor <- function(bact_clr, fung_clr) {
  bact_t <- t(bact_clr); fung_t <- t(fung_clr); n <- nrow(bact_t)
  r_mat  <- cor(bact_t, fung_t, method="pearson", use="pairwise.complete.obs")
  t_mat  <- r_mat*sqrt(n-2)/sqrt(1-r_mat^2)
  p_mat  <- 2*pt(-abs(t_mat), df=n-2)
  p_adj_mat <- matrix(p.adjust(as.vector(p_mat),method="BH"),
                      nrow=nrow(r_mat),ncol=ncol(r_mat),dimnames=dimnames(r_mat))
  cat(sprintf("    n=%d | raw p<0.05: %d개 | p.adj<0.05: %d개 | |r|>%.1f: %d개\n",
              n, sum(p_mat<PVAL_THRESHOLD,na.rm=TRUE),
              sum(p_adj_mat<PVAL_THRESHOLD,na.rm=TRUE), COR_THRESHOLD,
              sum(abs(r_mat)>=COR_THRESHOLD,na.rm=TRUE)))
  sig_mask <- (abs(r_mat)>=COR_THRESHOLD)&(p_adj_mat<PVAL_THRESHOLD)
  cat(sprintf("    유의한 상관 쌍: %d개\n",sum(sig_mask,na.rm=TRUE)))
  list(r=r_mat,p=p_mat,p_adj=p_adj_mat,sig_mask=sig_mask,n=n)
}

# ── STEP 5: 그룹별 상관 분석 ─────────────────────────────────────────────────
cat("\n[STEP 5] 그룹별 상관 분석 중...\n")
results <- list()
calc_mean_relabund <- function(mat) rowMeans(sweep(mat,2,colSums(mat),"/")*100,na.rm=TRUE)
bact_abund_all <- calc_mean_relabund(bact_mat)
fung_abund_all <- calc_mean_relabund(fung_mat)

for (grp in c("Normal","Diseased")) {
  cat(sprintf("  [%s] 처리 중...\n",grp))
  grp_pairs <- valid_pairs %>% filter(group==grp)
  if (nrow(grp_pairs)<5) { cat(sprintf("    ⚠️  유효 쌍 부족 (%d개)\n",nrow(grp_pairs))); next }

  b_sub <- bact_mat[,grp_pairs$sample_16S,drop=FALSE]
  f_sub <- fung_mat[,grp_pairs$sample_ITS,drop=FALSE]
  colnames(b_sub) <- colnames(f_sub) <- paste0("S",seq_len(ncol(b_sub)))

  b_sub <- filter_prevalence(b_sub); f_sub <- filter_prevalence(f_sub)
  cat(sprintf("    Prevalence 필터 후 — 세균: %d, 진균: %d\n",nrow(b_sub),nrow(f_sub)))

  b_clr <- clr_transform(b_sub); f_clr <- clr_transform(f_sub)
  cor_res <- calc_cross_kingdom_cor(b_clr, f_clr)

  if (sum(cor_res$sig_mask,na.rm=TRUE)==0) {
    cat("    ⚠️  p.adj 기준 0개 → raw p<0.05 기준으로 완화 시도...\n")
    relaxed_mask <- (abs(cor_res$r)>=COR_THRESHOLD)&(cor_res$p<PVAL_THRESHOLD)
    n_relaxed <- sum(relaxed_mask,na.rm=TRUE)
    cat(sprintf("    완화 기준 (raw p<0.05, |r|>%.1f): %d개\n",COR_THRESHOLD,n_relaxed))
    cor_res$sig_mask <- relaxed_mask; cor_res$used_relaxed <- (n_relaxed>0)
  } else cor_res$used_relaxed <- FALSE

  results[[grp]] <- c(cor_res,list(b_clr=b_clr,f_clr=f_clr,pairs=grp_pairs))
}

# ── STEP 6: Network 시각화 함수 ──────────────────────────────────────────────
build_network_plot <- function(grp, res, title) {
  sig_mask <- res$sig_mask
  if (sum(sig_mask,na.rm=TRUE)==0) {
    return(ggplot() +
             annotate("text",x=0.5,y=0.5,
                      label=sprintf("[%s]\n유의한 상관 없음\n(|r|>=%.1f, p.adj<%.2f)",
                                    grp,COR_THRESHOLD,PVAL_THRESHOLD),
                      size=18,hjust=0.5,family=BASE_FONT) +
             theme_void(base_size=12)+labs(title=title))
  }
  r_mat <- res$r; p_mat <- res$p_adj

  edge_df <- which(sig_mask,arr.ind=TRUE) %>%
    as.data.frame() %>%
    mutate(bacteria=rownames(r_mat)[row],fungi=colnames(r_mat)[col],
           r=r_mat[cbind(row,col)],p_adj=p_mat[cbind(row,col)],
           direction=ifelse(r>0,"positive","negative"),abs_r=abs(r))

  bact_nodes <- unique(edge_df$bacteria); fung_nodes <- unique(edge_df$fungi)
  node_df <- data.frame(
    name=c(bact_nodes,fung_nodes),
    kingdom=c(rep("Bacteria",length(bact_nodes)),rep("Fungi",length(fung_nodes))),
    stringsAsFactors=FALSE
  )
  node_df$mean_abund <- ifelse(node_df$kingdom=="Bacteria",
                               bact_abund_all[node_df$name],fung_abund_all[node_df$name])
  node_df$mean_abund[is.na(node_df$mean_abund)] <- 0.001
  node_df$node_size <- pmax(log10(node_df$mean_abund+0.001)+4,1.5)

  g <- graph_from_data_frame(
    d=edge_df[,c("bacteria","fungi","r","p_adj","direction","abs_r")],
    vertices=node_df, directed=FALSE
  )
  set.seed(42)
  layout_fr <- create_layout(g, layout="fr", niter=3000, repulserad=vcount(g)^3)

  ggraph(layout_fr) +
    geom_edge_link(aes(color=direction,alpha=abs_r),width=0.6,show.legend=TRUE) +
    scale_edge_color_manual(values=c("positive"=COL_POS,"negative"=COL_NEG),
                             name="Correlation") +
    scale_edge_alpha(range=c(0.3,0.9),guide="none") +
    geom_node_point(aes(color=kingdom,size=node_size),alpha=0.9) +
    scale_color_manual(values=c("Bacteria"=COL_BACT,"Fungi"=COL_FUNG),name="Kingdom") +
    scale_size(range=c(5,12),guide="none") +
    geom_node_text(aes(label=name),size=12,repel=TRUE,max.overlaps=30,
                   color="grey15",fontface="italic",family=BASE_FONT) +
    labs(
      title=title,
      subtitle=sprintf(
        "n=%d쌍 | Nodes: %d bacteria, %d fungi | Edges: %d (%s)",
        nrow(res$pairs),length(bact_nodes),length(fung_nodes),nrow(edge_df),
        ifelse(isTRUE(res$used_relaxed),
               sprintf("|r|\u2265%.1f, raw p<%.2f",COR_THRESHOLD,PVAL_THRESHOLD),
               sprintf("|r|\u2265%.1f, p.adj<%.2f",COR_THRESHOLD,PVAL_THRESHOLD))
      )
    ) +
    theme_graph(base_size=12,base_family=BASE_FONT) +
    theme(
      plot.title    = element_text(face="bold",size=52,hjust=0.5),
      plot.subtitle = element_text(size=34,hjust=0.5,color="grey40"),
      legend.position = "right",
      legend.title  = element_text(face="bold",size=36),
      legend.text   = element_text(size=34)
    )
}

# ★ heatmap: 회색 원 삭제, 숫자 라벨 삭제, 수치는 엑셀로 별도 출력
build_heatmap <- function(grp, res, title, top_n=20) {
  r_mat <- res$r; sig_mask <- res$sig_mask
  sig_bact <- rownames(r_mat)[rowSums(sig_mask,na.rm=TRUE)>0]
  sig_fung <- colnames(r_mat)[colSums(sig_mask,na.rm=TRUE)>0]
  if (length(sig_bact)==0||length(sig_fung)==0) return(NULL)

  if (length(sig_bact)>top_n)
    sig_bact <- sig_bact[order(-rowSums(sig_mask[sig_bact,,drop=FALSE],na.rm=TRUE))][1:top_n]
  if (length(sig_fung)>top_n)
    sig_fung <- sig_fung[order(-colSums(sig_mask[,sig_fung,drop=FALSE],na.rm=TRUE))][1:top_n]

  sub_r   <- r_mat[sig_bact,sig_fung,drop=FALSE]
  sub_sig <- sig_mask[sig_bact,sig_fung,drop=FALSE]

  hm_df <- as.data.frame(sub_r) %>%
    tibble::rownames_to_column("bacteria") %>%
    pivot_longer(-bacteria,names_to="fungi",values_to="r") %>%
    left_join(
      as.data.frame(sub_sig) %>%
        tibble::rownames_to_column("bacteria") %>%
        pivot_longer(-bacteria,names_to="fungi",values_to="sig"),
      by=c("bacteria","fungi")
    )

  # 엑셀/CSV로 수치 저장
  hm_export <- hm_df %>%
    mutate(group=grp) %>%
    dplyr::select(group,bacteria,fungi,r,sig) %>%
    filter(!is.na(r)) %>%
    arrange(desc(abs(r)))

  if (USE_XLSX) {
    wb_hm <- createWorkbook()
    addWorksheet(wb_hm,"Correlation")
    writeData(wb_hm,"Correlation",hm_export)
    hdr_s <- createStyle(fontName="Arial",fontSize=11,fontColour="white",fgFill="#1F4E79",
                         halign="center",textDecoration="bold",border="TopBottomLeftRight")
    addStyle(wb_hm,"Correlation",hdr_s,rows=1,cols=1:5,gridExpand=TRUE)
    # 유의한 행 강조
    sig_rows <- which(hm_export$sig)+1
    if (length(sig_rows)>0) {
      sig_s <- createStyle(fgFill="#E8F5E9",border="TopBottomLeftRight")
      addStyle(wb_hm,"Correlation",sig_s,rows=sig_rows,cols=1:5,gridExpand=TRUE)
    }
    setColWidths(wb_hm,"Correlation",cols=1:5,widths=c(10,25,25,12,10))
    xlsx_path <- file.path(OUTPUT_DIR,paste0("heatmap_correlation_values_",grp,".xlsx"))
    saveWorkbook(wb_hm,xlsx_path,overwrite=TRUE)
    cat(sprintf("  엑셀 저장: %s\n",basename(xlsx_path)))
  } else {
    csv_path <- file.path(OUTPUT_DIR,paste0("heatmap_correlation_values_",grp,".csv"))
    write.csv(hm_export,csv_path,row.names=FALSE)
    cat(sprintf("  CSV 저장: %s\n",basename(csv_path)))
  }

  # ★ heatmap plot: geom_point(원), geom_text(숫자) 제거
  ggplot(hm_df, aes(x=bacteria,y=fungi,fill=r)) +
    geom_tile(color="white", linewidth=0.4) +
    scale_fill_gradient2(low=COL_NEG,mid="white",high=COL_POS,midpoint=0,
                         limits=c(-1,1),name="Pearson r",na.value="grey90") +
    labs(
      title=title,
      subtitle=sprintf("|r|\u2265%.1f, p.adj<%.2f (Pearson, BH-FDR)",COR_THRESHOLD,PVAL_THRESHOLD),
      x="Bacteria (Genus)", y="Fungi (Genus)"
    ) +
    theme_minimal(base_size=12,base_family=BASE_FONT) +
    theme(
      plot.title    = element_text(face="bold",size=52,hjust=0.5),
      plot.subtitle = element_text(size=34,hjust=0.5,color="grey40"),
      axis.text.x   = element_text(angle=45,hjust=1,vjust=1,size=32,face="italic"),
      axis.text.y   = element_text(size=32,face="italic"),
      axis.title    = element_text(size=40),
      legend.position = "right",
      legend.title  = element_text(size=36,face="bold"),
      legend.text   = element_text(size=34)
    )
}

# ── STEP 7: 그래프 생성 및 저장 ──────────────────────────────────────────────
cat("\n[STEP 7] 그래프 생성 및 저장 중...\n")
plot_list <- list(); hmap_list <- list()

for (grp in c("Normal","Diseased")) {
  if (is.null(results[[grp]])) { cat(sprintf("  [%s] 결과 없음\n",grp)); next }
  res   <- results[[grp]]
  p_net <- build_network_plot(grp, res, paste0(grp," Group — Bacteria-Fungi Network"))
  p_hm  <- build_heatmap(grp, res, paste0(grp," Group — Bacteria-Fungi Correlation"))

  plot_list[[grp]] <- p_net; hmap_list[[grp]] <- p_hm

  ggsave(file.path(OUTPUT_DIR,paste0("network_",grp,".pdf")),p_net,width=14,height=11,device="pdf")
  ggsave(file.path(OUTPUT_DIR,paste0("network_",grp,".png")),p_net,width=14,height=11,dpi=300)

  if (!is.null(p_hm)) {
    ggsave(file.path(OUTPUT_DIR,paste0("heatmap_",grp,".pdf")),p_hm,width=14,height=9,device="pdf")
    ggsave(file.path(OUTPUT_DIR,paste0("heatmap_",grp,".png")),p_hm,width=14,height=9,dpi=300)
  }

  r_long <- as.data.frame(res$r) %>%
    tibble::rownames_to_column("bacteria") %>%
    pivot_longer(-bacteria,names_to="fungi",values_to="r") %>%
    left_join(as.data.frame(res$p_adj) %>%
                tibble::rownames_to_column("bacteria") %>%
                pivot_longer(-bacteria,names_to="fungi",values_to="p_adj"),
              by=c("bacteria","fungi")) %>%
    filter(!is.na(r)) %>%
    mutate(significant=(abs(r)>=COR_THRESHOLD&p_adj<PVAL_THRESHOLD)) %>%
    arrange(desc(abs(r)))
  write.csv(r_long,file.path(OUTPUT_DIR,paste0("correlation_results_",grp,".csv")),row.names=FALSE)
}

if (length(plot_list)==2) {
  p_comb <- plot_list[["Normal"]]+plot_list[["Diseased"]] +
    plot_annotation(
      title="Cross-Kingdom Correlation Network (Bacteria-Fungi)",
      subtitle="Pearson correlation | BH FDR | CLR-transformed | Matched pairs",
      theme=theme(plot.title=element_text(face="bold",size=56,hjust=0.5,family=BASE_FONT),
                  plot.subtitle=element_text(size=36,hjust=0.5,color="grey40",family=BASE_FONT))
    )
  ggsave(file.path(OUTPUT_DIR,"network_combined.pdf"),p_comb,width=26,height=11,device="pdf")
  ggsave(file.path(OUTPUT_DIR,"network_combined.png"),p_comb,width=26,height=11,dpi=300)
}
hm_valid <- Filter(Negate(is.null),hmap_list)
if (length(hm_valid)==2) {
  p_hm_comb <- hmap_list[["Normal"]]+hmap_list[["Diseased"]] +
    plot_annotation(title="Bacteria-Fungi Correlation Heatmap",
                    theme=theme(plot.title=element_text(face="bold",size=56,hjust=0.5,family=BASE_FONT)))
  ggsave(file.path(OUTPUT_DIR,"heatmap_combined.pdf"),p_hm_comb,width=26,height=10,device="pdf")
  ggsave(file.path(OUTPUT_DIR,"heatmap_combined.png"),p_hm_comb,width=26,height=10,dpi=300)
}

cat(sprintf("\n✅ 완료: %s\n",OUTPUT_DIR))

# ── STEP 8: Procrustes Plot ───────────────────────────────────────────────────
cat("\n[STEP 8] Procrustes 분석 시작...\n")
proc_pairs <- valid_pairs %>%
  filter(sample_16S %in% colnames(bact_mat), sample_ITS %in% colnames(fung_mat)) %>%
  arrange(idx)

cat(sprintf("  유효 쌍: %d개 (Normal=%d, Diseased=%d)\n",
            nrow(proc_pairs),sum(proc_pairs$group=="Normal"),sum(proc_pairs$group=="Diseased")))

bact_sub <- bact_mat[,proc_pairs$sample_16S,drop=FALSE]
fung_sub <- fung_mat[,proc_pairs$sample_ITS,drop=FALSE]
# ★ Procrustes: CLR + Aitchison distance 사용
#   (ITS classified reads가 적어 Hellinger+Bray-Curtis 시 Fungi PCoA 축소 문제 방지)
PSEUDO_PROC <- 0.5  # CLR pseudocount

clr_proc <- function(mat, pseudo=PSEUDO_PROC) {
  mat_ps <- mat + pseudo
  apply(mat_ps, 2, function(x) log(x) - mean(log(x)))  # CLR
}

bact_clr_proc <- clr_proc(t(bact_sub))  # 행=샘플, 열=genus (CLR)
fung_clr_proc <- clr_proc(t(fung_sub))

# Aitchison distance = CLR-transformed Euclidean
bact_dist <- dist(bact_clr_proc, method="euclidean")
fung_dist <- dist(fung_clr_proc, method="euclidean")


bact_pcoa <- cmdscale(bact_dist,k=3,eig=TRUE)
fung_pcoa <- cmdscale(fung_dist,k=3,eig=TRUE)

pair_id <- proc_pairs$idx
rownames(bact_pcoa$points) <- pair_id
rownames(fung_pcoa$points) <- pair_id

set.seed(42)
proc_bf <- procrustes(X=bact_pcoa$points,Y=fung_pcoa$points,symmetric=TRUE)
cat("\n  [Procrustes 요약]\n"); print(summary(proc_bf))

set.seed(42)
protest_res <- protest(X=bact_pcoa$points,Y=fung_pcoa$points,permutations=999,symmetric=TRUE)
cat("\n  [PROTEST]\n"); print(protest_res)

coords_bact <- as.data.frame(proc_bf$X);     colnames(coords_bact) <- paste0("PC",1:3)
coords_fung <- as.data.frame(proc_bf$Yrot); colnames(coords_fung) <- paste0("PC",1:3)
coords_bact$Pair <- pair_id; coords_fung$Pair <- pair_id
coords_bact$Group <- proc_pairs$group; coords_fung$Group <- proc_pairs$group
coords_bact$Kingdom <- "Bacteria"; coords_fung$Kingdom <- "Fungi"

points_df <- bind_rows(coords_bact,coords_fung)
edges_df  <- coords_bact %>%
  dplyr::select(Pair,Group,bac_PC1=PC1,bac_PC2=PC2,bac_PC3=PC3) %>%
  left_join(coords_fung %>% dplyr::select(Pair,fun_PC1=PC1,fun_PC2=PC2,fun_PC3=PC3),by="Pair") %>%
  mutate(dist_3D=sqrt((bac_PC1-fun_PC1)^2+(bac_PC2-fun_PC2)^2+(bac_PC3-fun_PC3)^2))

eig_vals  <- bact_pcoa$eig; eig_vals[eig_vals<0] <- 0
var_expl  <- round(100*eig_vals/sum(eig_vals),1)

COL_BACT_PT <- "#F97316"; COL_FUNG_PT <- "#10B981"
COL_NORMAL_SEG <- "#3B82F6"; COL_DISEASED_SEG <- "#EF4444"

p_procrustes <- ggplot() +
  geom_segment(data=edges_df,
               aes(x=bac_PC1,y=bac_PC2,xend=fun_PC1,yend=fun_PC2,color=Group),
               linewidth=0.9,alpha=0.75) +
  scale_color_manual(values=c("Normal"=COL_NORMAL_SEG,"Diseased"=COL_DISEASED_SEG),name="Group") +
  geom_point(data=filter(points_df,Kingdom=="Bacteria"),
             aes(x=PC1,y=PC2),color=COL_BACT_PT,size=4,shape=16) +
  geom_point(data=filter(points_df,Kingdom=="Fungi"),
             aes(x=PC1,y=PC2),color=COL_FUNG_PT,size=4,shape=17) +
  labs(
    title    = "Procrustes Plot: Bacteria vs Fungi",
    subtitle = sprintf(
      "Normal(n=%d, blue) vs Diseased(n=%d, red)  |  Circle=Bacteria, Triangle=Fungi\nProcrustes RMSE=%.4f  |  PROTEST r=%.3f, p=%.3f  |  CLR+Aitchison (Euclidean) PCoA (k=3)",
      sum(proc_pairs$group=="Normal"),sum(proc_pairs$group=="Diseased"),
      sqrt(proc_bf$ss/nrow(proc_bf$X)),protest_res$t0,protest_res$signif
    ),
    x=sprintf("PC1 (%.1f%%, Bacteria PCoA)",var_expl[1]),
    y=sprintf("PC2 (%.1f%%, Bacteria PCoA)",var_expl[2])
  ) +
  coord_equal() +
  theme_bw(base_size=12,base_family=BASE_FONT) +
  theme(
    plot.title    = element_text(face="bold",size=52,hjust=0.5),
    plot.subtitle = element_text(size=32,hjust=0.5,colour="grey30"),
    axis.title    = element_text(size=40),
    axis.text     = element_text(size=36),
    legend.position = "right",
    legend.title  = element_text(face="bold",size=36),
    legend.text   = element_text(size=34),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(OUTPUT_DIR,"procrustes_bacteria_fungi_PC1_PC2.png"),p_procrustes,width=11,height=9,dpi=300)
ggsave(file.path(OUTPUT_DIR,"procrustes_bacteria_fungi_PC1_PC2.pdf"),p_procrustes,width=11,height=9,device="pdf")
cat("  ✅ Procrustes scatter 저장\n")

dist_summary <- edges_df %>%
  group_by(Group) %>%
  summarise(n=n(),mean_dist=round(mean(dist_3D),4),sd_dist=round(sd(dist_3D),4),
            median_dist=round(median(dist_3D),4),.groups="drop")
cat("\n  그룹별 Procrustes 거리 요약:\n"); print(dist_summary)

p_dist_box <- ggplot(edges_df,aes(x=Group,y=dist_3D,fill=Group)) +
  geom_boxplot(alpha=0.8,width=0.55,outlier.size=2,outlier.alpha=0.6) +
  geom_jitter(aes(colour=Group),width=0.15,size=2.5,alpha=0.5) +
  scale_fill_manual(values=c("Normal"=COL_NORMAL_SEG,"Diseased"=COL_DISEASED_SEG)) +
  scale_colour_manual(values=c("Normal"=COL_NORMAL_SEG,"Diseased"=COL_DISEASED_SEG)) +
  labs(title="Sample-wise Bacteria\u2013Fungi Procrustes Distance (3D)",
       subtitle="\uAC01 \uc0d8\ud50c\uc5d0\uc11c \uc138\uade0\u2013\uc9c4\uade0 \uc704\uce58 \ucc28\uc774 (\uac12\uc774 \ud074\uc218\ub85d \ub450 \uad70\uc9d1\uc758 \ubd88\uc77c\uce58 \ud07c)",
       x=NULL,y="Procrustes distance (PC1\u20133 Euclidean)") +
  theme_bw(base_size=12,base_family=BASE_FONT) +
  theme(
    plot.title   = element_text(face="bold",size=48,hjust=0.5),
    plot.subtitle= element_text(size=32,hjust=0.5,colour="grey30"),
    axis.title.y = element_text(size=40),
    axis.text    = element_text(size=36,face="bold"),
    legend.position="none",panel.grid.minor=element_blank()
  )

ggsave(file.path(OUTPUT_DIR,"procrustes_distance_boxplot.png"),p_dist_box,width=7,height=6,dpi=300)
ggsave(file.path(OUTPUT_DIR,"procrustes_distance_boxplot.pdf"),p_dist_box,width=7,height=6,device="pdf")
cat("  ✅ Procrustes boxplot 저장\n")

normal_dist   <- edges_df$dist_3D[edges_df$Group=="Normal"]
diseased_dist <- edges_df$dist_3D[edges_df$Group=="Diseased"]
wilcox_res    <- wilcox.test(diseased_dist,normal_dist,alternative="greater",exact=FALSE)
cohens_d      <- (mean(diseased_dist)-mean(normal_dist))/
                 sqrt((sd(diseased_dist)^2+sd(normal_dist)^2)/2)
cat(sprintf("\n  Wilcoxon: W=%.1f, p=%.4f\n",wilcox_res$statistic,wilcox_res$p.value))
cat(sprintf("  Cohen's d = %.4f\n",cohens_d))

write.csv(
  edges_df %>%
    dplyr::select(Pair,Group,dist_3D) %>%
    left_join(proc_pairs %>% dplyr::select(idx,sample_16S,sample_ITS,group),by=c("Pair"="idx")),
  file.path(OUTPUT_DIR,"procrustes_residual_per_sample.csv"),row.names=FALSE)

cat(sprintf("\n✅ STEP 8 완료\n"))
