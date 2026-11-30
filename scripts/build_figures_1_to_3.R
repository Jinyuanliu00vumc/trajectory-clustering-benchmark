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

# Figure 1. The five preprocessing alternatives feed separate resampling runs.
flow <- ggplot() +
  coord_cartesian(xlim=c(0,100),ylim=c(0,100),expand=FALSE) +
  theme_void(base_family="sans") + theme(plot.margin=margin(5,7,5,7))
box <- function(xmin,xmax,ymin,ymax,fill="white",border="#C9D4DF") {
  annotate("rect",xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,
           fill=fill,colour=border,linewidth=.48)
}
label <- function(x,y,label,size=3.3,bold=FALSE,hjust=.5,colour=ink) {
  annotate("text",x=x,y=y,label=label,size=size,hjust=hjust,colour=colour,
           fontface=if(bold) "bold" else "plain",lineheight=.97)
}
arrow_line <- function(x,y,xend,yend,head=TRUE) {
  geom_segment(data=data.frame(x,y,xend,yend),aes(x,y,xend=xend,yend=yend),
               colour="#647588",linewidth=.48,
               arrow=if(head) grid::arrow(type="closed",length=grid::unit(2.1,"mm")) else NULL)
}
centers <- seq(11,89,by=19.5)
flow <- flow +
  box(35,65,90,98,"#EAF3F8") + label(50,94,"Clinical source records",3.55,TRUE) +
  arrow_line(50,90,50,84) +
  box(1.1,98.9,41,83,"#F4F8FB","#A9BED0") +
  label(50,78.8,"Preprocess and resample separately for each strategy",3.42,TRUE) +
  box(centers-8.65,centers+8.65,63,74) +
  label(centers,70.5,labels,3.4,TRUE) +
  label(centers,66,c("Complete cases","Cross-sectional MICE","Longitudinal MICE",
                      "Fill missing values","Replace all values"),2.7) +
  arrow_line(centers,63,centers,58.2) +
  box(centers-8.65,centers+8.65,48.5,58,"white") +
  label(centers,53.1,rep("Own preprocessed\nsource dataset",5),2.8) +
  label(50,44.7,"Fit the eCDF–copula model within each source group and generate complete trajectories",3.0) +
  arrow_line(50,41,50,35) +
  box(1.1,98.9,2,35,"#F4F8FB","#A9BED0") +
  label(50,31,"Use the same trajectories for all clustering methods within each synthetic dataset",3.24,TRUE) +
  box(21,79,21,27,"white") +
  label(50,24,"Prepare the total-score or item-derived PC trajectories",3.02) +
  arrow_line(50,21,50,18.2,FALSE) + arrow_line(25,18.2,75,18.2,FALSE) +
  arrow_line(c(25,75),c(18.2,18.2),c(25,75),c(15.1,15.1)) +
  box(c(4,54),c(46,96),8.2,15,"white") +
  label(c(25,75),11.55,c("Fit at the known cluster count","Fit two to five clusters and select by CHI"),3.0,TRUE) +
  label(50,4.9,"Use ARI to compare each partition with the source-group reference labels",2.97)
save_pdf(flow,"Figure 1 Benchmark Workflow.pdf",7.05,5.25)

# Figure 2. Use all ten source/group combinations and distinguish scales.
checks <- read.csv("data/results/generator_marginal_checks.csv")
fidelity <- read.csv("data/results/generator_fidelity_summary.csv")
fidelity <- subset(fidelity,block=="all")
stopifnot(nrow(fidelity)==10,all(fidelity$n_synthetic==2000),all(checks$support_preserved),
          round(range(checks$empirical_cdf_max_difference),3)==c(0,.033),
          round(range(fidelity$mean_abs_rank_error),3)==c(.015,.102),
          round(range(fidelity$q95_abs_rank_error),3)==c(.036,.233))
max_marginal <- aggregate(empirical_cdf_max_difference~source+group,checks,max)
fd <- merge(fidelity,max_marginal,by=c("source","group"),sort=FALSE)
stopifnot(nrow(fd)==10, all(table(fd$source,fd$group)==1))
fd$group <- factor(fd$group,levels=c("Remitted","Control"))
fd$row <- 6 - match(fd$source,strategies) + ifelse(fd$group=="Remitted", .16,-.16)
group_scale <- scale_colour_manual(values=c(Remitted="#12658B",Control="#B54F15"),name=NULL)
base_fid <- ggplot(fd,aes(y=row,colour=group)) +
  scale_y_continuous(breaks=5:1,labels=labels,limits=c(.55,5.43),expand=expansion(0)) +
  group_scale + labs(y=NULL) + journal +
  theme(panel.grid.major.x=element_line(colour=grid_line,linewidth=.34),
        panel.grid.major.y=element_line(colour="#EDF1F5",linewidth=.34),
        axis.ticks.y=element_blank())
p_a <- base_fid +
  geom_point(aes(x=empirical_cdf_max_difference),size=2.2) +
  scale_x_continuous(breaks=seq(0,.03,.01), limits=c(-.0015,.035),labels=scales::label_number(accuracy=.01)) +
  labs(title="a  Marginal distributions", x="Maximum absolute eCDF difference")
p_b <- base_fid +
  geom_segment(aes(x=mean_abs_rank_error,xend=q95_abs_rank_error,yend=row),linewidth=.51,show.legend=FALSE) +
  geom_point(aes(x=mean_abs_rank_error),size=2.2,show.legend=FALSE) +
  geom_point(aes(x=q95_abs_rank_error),shape=21,fill="white",size=2.2,stroke=.65,show.legend=FALSE) +
  scale_x_continuous(breaks=seq(0,.25,.05),limits=c(-.003,.25),labels=scales::label_number(accuracy=.01)) +
  labs(title="b  Dependence across outcomes and visits", x="Absolute Spearman correlation difference") +
  theme(axis.text.y=element_blank())
save_pdf((p_a|p_b)+plot_layout(guides="collect",widths=c(1,1.14)) & theme(legend.position="bottom"),
         "Figure 2 Resampling Fidelity.pdf",7.05,3.55)
offsets <- setNames(c(-.23,0,.23),methods)
fixed <- function(d,title) {
  d <- d[order(d$source,d$method,d$seed),]
  d$method <- factor(d$method,levels=methods)
  d$center <- match(d$source,strategies) + offsets[as.character(d$method)]
  d$x <- d$center + ave(d$seed,d$center,FUN=function(x) seq(-.064,.064,length.out=length(x)))
  averages <- aggregate(supplied_ari~center+method,d,mean)
  counts <- as.integer(table(factor(d$source,levels=strategies))/length(methods))
  ggplot(d,aes(colour=method)) +
    geom_line(data=subset(d,method %in% c("GBMT","flexmix")),
              aes(x=x,y=supplied_ari,group=interaction(source,seed)),
              colour="#BCC9D3",linewidth=.36,alpha=.7) +
    geom_point(aes(x=x,y=supplied_ari,shape=method), alpha=.78,size=1.7) +
    geom_segment(data=averages,
                 aes(x=center-.083,xend=center+.083,y=supplied_ari,yend=supplied_ari),
                 linewidth=.85, lineend="round", show.legend=FALSE) +
    scale_colour_manual(values=palette,name=NULL) +
    scale_shape_manual(values=shapes,name=NULL) +
    scale_x_continuous(breaks=seq_along(labels), labels=paste0(labels,"\n(",counts,")"),
                       limits=c(.52,5.48), expand=expansion(0)) +
    scale_y_continuous(breaks=seq(0,.8,.2), limits=c(0,.84), expand=expansion(0)) +
    labs(title=title, y="Adjusted Rand index", x=NULL) + journal +
    theme(axis.ticks.x=element_blank())
}
p <- (fixed(s2,"a  SCE2 · Total-score trajectories") /
        fixed(s3,"b  SCE3 · Item-derived PC trajectories")) +
  plot_layout(guides="collect") & theme(legend.position="bottom")
save_pdf(p,"Figure 3 Fixed Count Recovery.pdf",7.05,5.25)
