# Manuscript 128695 | Figure 3 | External replication
# In RStudio use Source. Alternatively:
# Rscript Figure3_WJGO_v2.R [GSE50760_overlap.csv] [output_folder] [GSE44076_overlap.csv]
# Inputs contain Sichuan DEGs measurable in each external cohort, including
# genes below the external significance thresholds. No raw counts are needed.
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
root <- "inputs/Figure3"
file50 <- if (length(args)) args[1] else file.path(root, "Sichuan_GSE50760_all_overlapping_genes.csv")
out <- if (length(args) >= 2) args[2] else "results/Figure3"
file44 <- if (length(args) >= 3) args[3] else file.path(root, "Sichuan_DEGs_overlap_all_measurable_GSE44076_genes.csv")
if (!file.exists(file50)) stop("Missing GSE50760 input: ", file50)
if (!file.exists(file44)) stop("Missing GSE44076 input: ", file44)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/", mustWork = TRUE)
packages <- c("ggplot2","ragg","systemfonts","officer","rvg","xml2","zip")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
library(grid)
library(ggplot2)
font <- "Tahoma"
fonts <- systemfonts::system_fonts()
styles <- fonts$style[tolower(fonts$family) == "tahoma"]
if (!length(styles) || !any(grepl("bold", styles, ignore.case = TRUE)))
  stop("Install Tahoma regular and bold before rendering.")

# Cohort totals and pair counts are manuscript values. Overlap tables alone
# cannot recover the total number of DEGs in the external cohorts.
discovery <- 5299L
external <- c(GSE44076 = 2620L, GSE50760 = 858L)
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
concordance <- function(k, n) {
  sprintf("Directional concordance: %.2f%% (%s/%s)", 100*k/n, fmt(k), fmt(n))
}
direction_labels <- c("Both down"="Concordant down", "Both up"="Concordant up",
                      "Opposite"="Discordant")
colors <- c("Both down" = "#2166A5", "Both up" = "#D97913", "Opposite" = "#74518D")
classify <- function(x, y) {
  factor(ifelse(sign(x) != sign(y), "Opposite", ifelse(x > 0, "Both up", "Both down")),
         levels = names(colors))
}
read_overlap <- function(path, cohort) {
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  cols <- if (cohort == "GSE44076")
    c("Symbol","Sichuan_log2FC","GSE44076_logFC","GSE44076_adjP") else
    c("gene_symbol","Sichuan_log2FC","GSE50760_log2FC","GSE50760_adjusted_P_value")
  if (!all(cols %in% names(d))) stop(cohort, " missing columns: ",
    paste(setdiff(cols, names(d)), collapse = ", "))
  z <- d[cols]
  names(z) <- c("gene","x","y","adjusted_p")
  z$gene <- trimws(z$gene)
  if (anyNA(z$gene) || any(!nzchar(z$gene)) || anyDuplicated(z$gene))
    stop(cohort, ": resolve missing or duplicate gene symbols.")
  if (any(!is.finite(z$x)) || any(!is.finite(z$y)) || any(abs(z$x) <= 1) ||
      any(z$y == 0) || any(z$adjusted_p < 0 | z$adjusted_p > 1, na.rm = TRUE))
    stop(cohort, ": check fold changes, direction and adjusted P values.")
  z$direction <- classify(z$x, z$y)
  z$both <- !is.na(z$adjusted_p) & z$adjusted_p < 0.05 & abs(z$y) > 1
  flag <- if (cohort == "GSE44076" && "GSE44076_Regulation" %in% names(d))
    d$GSE44076_Regulation %in% c("Up","Down") else d$GSE50760_significant
  if (length(flag) && !isTRUE(all(as.logical(flag) == z$both)))
    stop(cohort, ": supplied significance flags disagree with the thresholds.")
  z
}
summarize_overlap <- function(z, cohort) {
  sp <- cor.test(z$x,z$y,method="spearman",exact=FALSE)
  pe <- cor.test(z$x,z$y,method="pearson")
  counts <- as.integer(table(z$direction[z$both]))
  data.frame(cohort, measurable=nrow(z), same=sum(z$direction!="Opposite"),
    rho=unname(sp$estimate), spearman_p=sp$p.value, pearson=unname(pe$estimate),
    pearson_p=pe$p.value, down=counts[1], up=counts[2], opposite=counts[3],
    source="Recalculated from overlap CSV")
}
z50 <- read_overlap(file50,"GSE50760")
s50 <- summarize_overlap(z50,"GSE50760")
z44 <- read_overlap(file44,"GSE44076")
s44 <- summarize_overlap(z44,"GSE44076")
summary_data <- rbind(s44,s50)
summary_data$both <- with(summary_data,down+up+opposite)
summary_data$same_both <- with(summary_data,down+up)
summary_data$percent_all <- with(summary_data,100*same/measurable)
summary_data$percent_both <- with(summary_data,100*same_both/both)
if (any(summary_data$both == 0 | summary_data$both > external |
        summary_data$measurable > discovery | summary_data$both >= summary_data$measurable))
  stop("Check the overlap input. Include all measurable discovery DEGs.")
if (any(summary_data$measurable != c(3799,4021)) ||
    any(summary_data$both != c(1460,597)))
  warning("Counts differ from manuscript 128695. Check the input versions.")
s44 <- summary_data[1,]
s50 <- summary_data[2,]
save_csv <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE,na="")
# A zero returned by cor.test here reflects numerical underflow.
report_p <- function(p) ifelse(p == 0, "< 2.2e-16", as.character(p))
reported <- summary_data
reported$spearman_p <- report_p(reported$spearman_p)
reported$pearson_p <- report_p(reported$pearson_p)
save_csv(reported,"Figure3_summary.csv")
# Preserve the original two CSV outputs.
save_csv(data.frame(Validation_category=c("Common Down","Common Up","Opposite"),
  n=as.integer(table(z50$direction))),"Figure3_GSE50760_observed_direction_counts.csv")
save_csv(data.frame(Method=c("Spearman","Pearson"),Correlation=c(s50$rho,s50$pearson),
  P_value=report_p(c(s50$spearman_p,s50$pearson_p)),Number_of_genes=nrow(z50)),
  "Figure3_GSE50760_correlation_statistics.csv")

# All dimensions below are millimetres. Each panel is drawn independently
# in PowerPoint, so its vector objects can be selected as a group.
width <- 167.64
height <- 154.94
gap <- 4
w <- (width-gap)/2
top <- 65
bottom <- height-top-gap
layout <- data.frame(tag=LETTERS[1:4],x=c(0,w+gap,0,w+gap),
  y=c(0,0,top+gap,top+gap),h=c(top,top,bottom,bottom))
mm <- function(x) unit(x,"mm")
ink <- "#18232F"
txt <- function(label,x,y,size=7,face="plain",just="centre",col="black") {
  grid.text(label,mm(x),unit(1,"npc")-mm(y),just=just,
    gp=gpar(fontfamily=font,fontsize=size,fontface=face,col=col,lineheight=10/7))
}
box <- function(x,y,b,h,title,lines,shade="#F2F6FA") {
  grid.rect(mm(x),unit(1,"npc")-mm(y+h/2),mm(b),mm(h),
    gp=gpar(fill=shade,col="#62798D",lwd=0.55))
  txt(title,x,y+4,7,"bold")
  if (nzchar(lines)) txt(lines,x,y+(h+4)/2+0.5)
}
arrow_to <- function(x,y,end_x,end_y) {
  grid.segments(mm(x),unit(1,"npc")-mm(y),mm(end_x),unit(1,"npc")-mm(end_y),
    arrow=arrow(length=mm(1.6),type="closed"),gp=gpar(col=ink,fill=ink,lwd=0.55))
}
correlation_label <- function(s) {
  estimate <- sprintf("%.4f",s$rho)
  if (is.na(s$spearman_p)) return(bquote("Spearman"~rho==.(estimate)))
  if (s$spearman_p < .001)
    return(bquote("Spearman"~rho==.(estimate)*","~~italic(P)<0.001))
  bquote("Spearman"~rho==.(estimate)*","~~italic(P)==.(signif(s$spearman_p,3)))
}
flow <- function(s, compact=FALSE) {
  is44 <- s$cohort=="GSE44076"
  platform <- if (is44) "Microarray, 98 pairs" else "RNA sequencing, 18 pairs"
  center <- w/2
  b <- (w-6)/2
  left <- 1+b/2
  right <- w-left
  # Match the discovery DEGs against all measurable external genes first.
  # The external DEG total is descriptive and does not restrict this match.
  box(left,6,b,20,"Sichuan cohort",
      paste0("RNA sequencing, 30 pairs\n",fmt(discovery)," DEGs"))
  box(right,6,b,20,s$cohort,
      paste0(platform,"\nAll measurable genes\n(including ",fmt(external[[s$cohort]])," DEGs)"))
  arrow_to(left,26,center-9,31)
  arrow_to(right,26,center+9,31)
  title <- paste("Sichuan DEGs measurable in",s$cohort)
  if (compact) {
    box(center,31,w-12,11,title,paste(fmt(s$measurable),"genes"),"#F4F5F6")
    arrow_to(center,42,center,46)
  } else {
    box(center,31,w-12,20,title,"","#F4F5F6")
    txt(paste(fmt(s$measurable),"genes"),center,39)
    txt(concordance(s$same,s$measurable),center,43)
    txt(correlation_label(s),center,47)
    arrow_to(center,51,center,55)
    box(center,55,w-12,10,"DEGs significant in both cohorts",
        paste(fmt(s$both),"genes"),"#F4F5F6")
  }
}
base <- theme_classic(base_size=7,base_family=font) +
  theme(text=element_text(color="black",lineheight=10/7),
    axis.title=element_text(size=7,face="bold"),axis.text=element_text(size=7,color="black"),
    axis.line=element_line(linewidth=.13),axis.ticks=element_line(linewidth=.13),
    axis.ticks.length=mm(1),axis.text.x=element_text(margin=margin(t=1,unit="mm")),
    axis.text.y=element_text(margin=margin(r=1,unit="mm")),
    legend.position="bottom",legend.text=element_text(size=7),
    legend.key.size=mm(3),legend.margin=margin(),plot.margin=margin(1,2,1,1,unit="mm"))
draw_plot <- function(p,y,h) {
  print(p,newpage=FALSE,vp=viewport(x=.5,y=unit(1,"npc")-mm(y+h/2),width=mm(w),height=mm(h)))
}
bars <- function(s,y,h) {
  txt(paste(fmt(s$both),"DEGs significant in both cohorts"),w/2,y+2,7,"bold")
  txt(concordance(s$same_both,s$both),w/2,y+6)
  d <- data.frame(direction=factor(names(colors),levels=names(colors)),
                  count=c(s$down,s$up,s$opposite))
  p <- ggplot(d,aes(direction,count,fill=direction)) +
    geom_col(width=.56) +
    geom_text(aes(label=count),family=font,fontface="bold",size=7/ggplot2::.pt,vjust=-.4) +
    scale_x_discrete(labels=direction_labels) +
    scale_fill_manual(values=colors,guide="none") +
    scale_y_continuous(expand=expansion(mult=c(0,.19))) +
    labs(x=NULL,y="Number of genes") + base
  draw_plot(p,y+9,h-9)
}
scatter <- function() {
  txt("All measurable Sichuan DEGs in GSE50760",w/2,8,7,"bold")
  txt(concordance(s50$same,s50$measurable),w/2,12)
  txt(correlation_label(s50),w/2,16)
  # Only the label positions are offset. Leaders start at observed coordinates.
  labels <- merge(z50,data.frame(gene=c("OTOP2","CA7","CST1","REG1A"),
    dx=c(-.35,1.0,-2.1,1.05),dy=c(-.85,-.72,.58,.85)),by="gene")
  fit <- lm(y~x,data=z50)
  p <- ggplot(z50,aes(x,y,color=direction)) +
    geom_hline(yintercept=0,linetype=2,linewidth=.14,color="#73777B") +
    geom_vline(xintercept=0,linetype=2,linewidth=.14,color="#73777B") +
    geom_point(size=.56,stroke=0,alpha=.68) +
    geom_abline(intercept=unname(coef(fit)[1]),slope=unname(coef(fit)[2]),linewidth=.23) +
    geom_segment(data=labels,aes(xend=x+dx,yend=y+dy),color=ink,linewidth=.15) +
    geom_point(data=labels,size=1,show.legend=FALSE) +
    geom_label(data=labels,aes(x=x+dx,y=y+dy,label=gene),family=font,fontface="italic",
      size=7/ggplot2::.pt,color="black",linewidth=0,label.padding=mm(.35),show.legend=FALSE) +
    scale_color_manual(values=colors,labels=direction_labels,name=NULL,drop=FALSE) +
    scale_x_continuous(expand=expansion(mult=.09)) +
    scale_y_continuous(expand=expansion(mult=.07)) +
    labs(x=expression(bold("Sichuan")~bold(log)[2]~bold("fold change")),
         y=expression(bold("GSE50760")~bold(log)[2]~bold("fold change"))) +
    guides(color=guide_legend(nrow=1,override.aes=list(size=1.4,alpha=1))) + base
  draw_plot(p,19,bottom-19)
}
panel <- function(tag) {
  txt(tag,.6,.5,10,"bold",c("left","top"))
  switch(tag,A=flow(s44),B=bars(s44,6,top-6),
    C={flow(s50,TRUE); bars(s50,47,bottom-47)},D=scatter())
}
draw <- function() {
  grid.newpage()
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i,]
    pushViewport(viewport(x=mm(pos$x),y=unit(1,"npc")-mm(pos$y),
      width=mm(w),height=mm(pos$h),just=c("left","top")))
    panel(pos$tag)
    popViewport()
  }
}

legend <- paste(
  "Figure 3. External replication of differential gene expression in colorectal cancer.",
  "(A) Sichuan differentially expressed genes (DEGs) measurable in GSE44076.",
  "(B) Expression changes among DEGs significant in both cohorts.",
  "(C) Corresponding analysis in GSE50760.",
  "(D) Tumor versus adjacent tissue log\u2082 fold changes in Sichuan and GSE50760.",
  "Concordance and Spearman correlations in A and D include all measurable Sichuan DEGs.",
  "Bars in B and C include genes meeting both thresholds in each cohort",
  "(adjusted P < 0.05 and absolute log\u2082 fold change > 1).",
  "Blue and orange indicate concordant downregulation and upregulation, respectively.",
  "Purple indicates discordant changes. Dashed lines mark zero. The black line shows the linear fit."
)
writeLines(enc2utf8(legend),file.path(out,"Figure3_legend.txt"),useBytes=TRUE)
render <- function(open_device) {
  open_device()
  on.exit(dev.off())
  draw()
}
render(function() ragg::agg_png(file.path(out,"Figure3_WJGO_v2_600dpi.png"),
  width,height,units="mm",res=600,background="white"))
render(function() ragg::agg_tiff(file.path(out,"Figure3_WJGO_v2_600dpi.tiff"),
  width,height,units="mm",res=600,compression="lzw",background="white"))
if (capabilities("cairo")) {
  render(function() cairo_pdf(file.path(out,"Figure3_WJGO_v2.pdf"),width/25.4,height/25.4,
                               family=font,bg="white"))
}

# One editable DrawingML group per panel. Match the slide canvas to the PNG.
export_ppt <- function() {
  doc <- officer::read_pptx()
  layouts <- officer::layout_summary(doc)
  blank <- layouts[layouts$layout=="Blank",]
  doc <- officer::add_slide(doc,layout=blank$layout[1],master=blank$master[1])
  for (i in seq_len(nrow(layout))) {
    pos <- layout[i,]
    loc <- officer::ph_location(left=pos$x/25.4,top=pos$y/25.4,
      width=w/25.4,height=pos$h/25.4,newlabel=paste("Panel",pos$tag))
    doc <- officer::ph_with(doc,rvg::dml(code=panel(pos$tag),editable=TRUE,bg="white"),location=loc)
  }
  doc <- officer::set_notes(doc,value=legend,location=officer::notes_location_type(type="body"))
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp,recursive=TRUE))
  draft <- file.path(tmp,"draft.pptx")
  print(doc,target=draft)
  folder <- file.path(tmp,"slides")
  utils::unzip(draft,exdir=folder)
  path <- file.path(folder,"ppt","presentation.xml")
  xml <- xml2::read_xml(path)
  size <- xml2::xml_find_first(xml,"//*[local-name()='sldSz']")
  xml2::xml_set_attr(size,"cx",sprintf("%.0f",width*36000))
  xml2::xml_set_attr(size,"cy",sprintf("%.0f",height*36000))
  xml2::xml_set_attr(size,"type","custom")
  xml2::write_xml(xml,path)
  zip::zipr(file.path(out,"Figure3_WJGO_v2_editable.pptx"),
    list.files(folder,all.files=TRUE,no..=TRUE),root=folder,include_directories=FALSE)
}
export_ppt()
capture.output(sessionInfo(),file=file.path(out,"Figure3_sessionInfo.txt"))
print(reported)
message("Figure 3 saved in ",out)
if (interactive()) draw()
