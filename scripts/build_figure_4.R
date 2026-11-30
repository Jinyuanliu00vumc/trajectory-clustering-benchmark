out <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(dir.exists(out))
r <- read.csv("output/clinical_selection_by_replicate.csv")
r$eligible <- tolower(r$search_eligible) == "true"
methods <- c("GBMT", "flexmix", "KML3D")
strategies <- c("CC", "MICE_CS", "MICE_L", "LME_S", "LME_F")
labels <- c("CC", "MICE-CS", "MICE-L", "LME-S", "LME-F")
primary <- subset(r, method %in% methods)
s2 <- subset(primary, scenario == "SCE2")
s3 <- subset(primary, scenario == "SCE3")
stopifnot(nrow(s2) == 45, nrow(s3) == 147,
          all(s2$eligible), all(s3$eligible),
          sum(s2$selected_requested_k == 2) == 37,
          sum(s3$selected_requested_k == 2) == 145,
          all(primary$selected_requested_k[primary$source != "LME_F"] == 2))
wide <- function(d) reshape(d[c("source","seed","method","input_md5","supplied_ari")],
                            timevar="method", idvar=c("source","seed"), direction="wide")
f2 <- wide(s2)
f3 <- wide(s3)
for (d in list(f2, f3)) {
  stopifnot(all(d$input_md5.GBMT == d$input_md5.flexmix),
            all(d$input_md5.GBMT == d$input_md5.KML3D))
}
stopifnot(all(f2$supplied_ari.GBMT > f2$supplied_ari.KML3D),
          all(f2$supplied_ari.flexmix > f2$supplied_ari.KML3D),
          sum(f3$supplied_ari.GBMT > f3$supplied_ari.flexmix) == 42)
lme <- subset(s2, source == "LME_F")
lme <- lme[order(lme$seed),]
g <- subset(lme, method == "GBMT")
km <- subset(lme, method == "KML3D")
stopifnot(all(g$selected_requested_k == c(5,5,3)),
          round(mean(g$supplied_ari),3) == 0.480,
          round(mean(g$selected_ari),3) == 0.272,
          round(mean(g$supplied_ari-km$supplied_ari),3) == 0.236,
          round(mean(g$selected_ari-km$selected_ari),3) == 0.031)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
ink <- "#17232E"
muted <- "#455361"
grid_line <- "#DFE5EB"
palette <- c(GBMT="#12658B", flexmix="#B54F15", KML3D="#24725C")
shapes <- c(GBMT=16, flexmix=17, KML3D=15)
journal <- theme_minimal(base_size=10, base_family="sans") +
  theme(text=element_text(colour=ink),
        axis.text=element_text(colour=muted, size=9),
        axis.title=element_text(colour=ink, size=10),
        axis.ticks=element_line(colour=muted, linewidth=.26),
        axis.ticks.length=grid::unit(2,"pt"),
        panel.grid.major=element_line(colour=grid_line, linewidth=.3),
        panel.grid.minor=element_blank(),
        panel.grid.major.x=element_blank(),
        plot.title=element_text(face="bold", size=10, margin=margin(b=5)),
        plot.margin=margin(4,7,5,7),
        legend.position="bottom", legend.box="horizontal",
        legend.key.width=grid::unit(14,"pt"),
        legend.margin=margin(1,0,1,0), legend.box.spacing=grid::unit(3,"pt"))
save_pdf <- function(p, name, width, height) {
  ggsave(file.path(out,name), p, width=width,height=height, device=grDevices::cairo_pdf,
         bg="white", units="in")
}

candidate <- read.csv("data/results/sce2_candidates.csv")
d <- subset(candidate, scenario=="SCE2" & source=="LME_F" & method=="GBMT")
stopifnot(nrow(d)==12, all(d$ari_usable), all(d$chi_usable),all(d$k==d$occupied_k))
for (s in 1:3) {
  z <- subset(d,seed==s)
  stopifnot(identical(sort(z$k),2:5),length(unique(z$input_md5))==1L,
            z$k[which.max(z$CHI)]==g$selected_requested_k[s])
}
d$dataset <- factor(paste("Dataset",d$seed))
d$role <- ifelse(d$k==2,"Known count",
                 ifelse(d$k==g$selected_requested_k[match(d$seed,g$seed)],"CHI-selected","Other candidate"))
d$role <- factor(d$role,levels=c("Known count","CHI-selected","Other candidate"))
measures <- rbind(transform(d,metric="CHI",value=CHI),
                  transform(d,metric="ARI",value=ARI))
measures$metric <- factor(measures$metric,levels=c("CHI","ARI"))
shape <- c("Known count"=21,"CHI-selected"=23,"Other candidate"=16)
fill <- c("Known count"="white","CHI-selected"="#B54F15","Other candidate"="#12658B")
line <- c("Known count"="#12658B","CHI-selected"="#B54F15","Other candidate"="#12658B")
p <- ggplot(measures,aes(k,value)) +
  geom_line(colour="#6E91A8", linewidth=.55) +
  geom_point(aes(shape=role,fill=role,colour=role), stroke=.75,size=2.45) +
  facet_grid(metric~dataset, scales="free_y", switch="y") +
  scale_x_continuous(breaks=2:5, limits=c(1.78,5.22), expand=expansion(0)) +
  scale_y_continuous(breaks=scales::breaks_pretty(n=4),expand=expansion(mult=c(.11,.13))) +
  scale_shape_manual(values=shape,name=NULL) +
  scale_fill_manual(values=fill,name=NULL) +
  scale_colour_manual(values=line,name=NULL) +
  labs(x="Candidate cluster count",y=NULL) + journal +
  theme(strip.text.x=element_text(face="bold",margin=margin(4,0,4,0)),
        strip.text.y.left=element_text(angle=90, size=9,margin=margin(0,4,0,0)),
        strip.placement="outside", panel.spacing=grid::unit(9,"pt"))
# Figure 4. Two scores on the same fitted candidates and the practical comparison.
pairs <- p +
  labs(title="a  GBMT candidate fits on the same three datasets") +
  theme(plot.title.position="plot")
gap <- data.frame(
  stage=factor(c("Known count","CHI-selected count"),levels=c("CHI-selected count","Known count")),
  value=c(mean(g$supplied_ari-km$supplied_ari),mean(g$selected_ari-km$selected_ari)),
  marker=c("Known count","CHI-selected")
)
gap_plot <- ggplot(gap,aes(y=stage,x=value)) +
  geom_segment(aes(x=0,xend=value,yend=stage),colour="#AEBFCB",linewidth=.65) +
  geom_point(aes(colour=marker,shape=marker,fill=marker),stroke=.8,size=2.5) +
  geom_text(aes(label=sprintf("%.3f",value)),hjust=-.55,size=2.9,colour=ink) +
  scale_x_continuous(breaks=seq(0,.25,.05),limits=c(-.008,.275)) +
  scale_colour_manual(values=line,guide="none") +
  scale_shape_manual(values=shape,guide="none") +
  scale_fill_manual(values=fill,guide="none") +
  journal + labs(title="b  Mean ARI advantage of GBMT over KML3D",
                 subtitle="SCE2 · LME-F · three shared datasets",x="GBMT minus KML3D",y=NULL) +
  theme(panel.grid.major.y=element_blank(),axis.ticks.y=element_blank(),
        panel.grid.major.x=element_line(colour=grid_line,linewidth=.3),plot.title.position="plot")

# Eligible searches are the denominator; the outcome is the requested count
# of the CHI-selected fit. The ledger covers the three benchmarked methods.
eligible <- subset(primary, eligible)
eligible$success <- as.integer(eligible$selected_requested_k==2)
eligible$available <- 1L
counts <- aggregate(cbind(success,available)~scenario+source,eligible,sum)
counts <- counts[order(match(counts$scenario,c("SCE2","SCE3")),
                       match(counts$source,strategies)),]
stopifnot(nrow(counts)==10,
          all(counts$success[counts$source!="LME_F"]==counts$available[counts$source!="LME_F"]),
          all(counts$success[counts$source=="LME_F"]==c(1L,28L)),
          all(counts$available[counts$source=="LME_F"]==c(9L,30L)))
overall <- aggregate(cbind(success,available)~scenario,counts,sum)
stopifnot(all(overall$success==c(37L,145L)),all(overall$available==c(45L,147L)))
strip_labels <- sprintf("%s  ·  %d/%d overall",overall$scenario,overall$success,overall$available)
counts$panel <- factor(counts$scenario, levels=overall$scenario, labels=strip_labels)
counts$strategy <- factor(counts$source,levels=rev(strategies),labels=rev(labels))
counts$rate <- counts$success/counts$available
counts$fraction <- sprintf("%d/%d",counts$success,counts$available)
counts$comparison <- ifelse(counts$source=="LME_F","LME-F","Other")

frequency <- ggplot(counts,aes(y=strategy,x=rate)) +
  geom_vline(xintercept=1,colour="#AABAC8",linewidth=.42) +
  geom_segment(aes(x=0,xend=rate,yend=strategy),colour="#C8D4DD",linewidth=.53) +
  geom_point(aes(colour=comparison,shape=comparison),size=2.35) +
  geom_text(aes(x=1.275,label=fraction),colour=ink,size=3.05,hjust=1) +
  facet_wrap(vars(panel),nrow=1) +
  scale_colour_manual(values=c("LME-F"="#B54F15","Other"="#12658B"),guide="none") +
  scale_shape_manual(values=c("LME-F"=18,"Other"=16),guide="none") +
  scale_x_continuous(breaks=c(0,.25,.5,.75,1),limits=c(-.04,1.31),
                     labels=scales::label_percent(accuracy=1),expand=expansion(0)) +
  labs(title="a  CHI selection of the known count in eligible searches",
       x="Searches selecting two clusters",y=NULL) +
  journal + theme(plot.title.position="plot",axis.ticks.y=element_blank(),
                  panel.grid.major.y=element_blank(),
                  panel.grid.major.x=element_line(colour="#E5ECF1",linewidth=.32),
                  panel.spacing.x=grid::unit(15,"pt"),
                  strip.text=element_text(face="bold",size=10,margin=margin(b=5)))
save_pdf(frequency/wrap_elements(full=gap_plot)+plot_layout(heights=c(2.6,1.44)),
         "Figure 4 Known and Selected Cluster Counts.pdf",7.05,4.85)
save_pdf(p+labs(title="GBMT candidate fits after full replacement in SCE2")+
           theme(plot.title.position="plot"),
         "Supplementary Figure CHI and ARI Candidate Fits.pdf",7.05,4.45)
