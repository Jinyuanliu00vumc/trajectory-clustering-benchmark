# Recreate the complete scheduled visit grid used for the MICE-CS workflow.
# Run only in the source data environment.
# Usage: Rscript --vanilla scripts/complete_mice_cs.R SOURCE.csv OUTPUT_DIR
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,file.exists(args[1]))
suppressPackageStartupMessages(library(mice))
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
visits<-c("screening","baseline",paste0("month_",sprintf("%02d",seq(2,24,2))))
outcomes<-c("ma_tot","hars_score",paste0("ma_",1:10),paste0("hars_",1:14,"_sev"))
fixed<-c("condition","age","sex","sex_xcount","race","ethnicity")
raw<-read.csv(args[1],stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(raw[c("subj_num","visit")]),!anyNA(raw[fixed]))
for(v in fixed) stopifnot(all(vapply(split(raw[[v]],raw$subj_num),
  function(x)length(unique(x))==1L,logical(1))))
ids<-sort(unique(raw$subj_num))
grid<-data.frame(subj_num=rep(ids,each=length(visits)),visit=rep(visits,length(ids)))
key<-function(x)paste(x$subj_num,x$visit,sep="|")
matched<-match(key(grid),key(raw))
full<-grid
for(v in fixed) full[[v]]<-raw[[v]][match(full$subj_num,raw$subj_num)]
for(v in outcomes) full[[v]]<-raw[[v]][matched]
fit_data<-full[c("visit",fixed,outcomes)]
for(v in c("visit","condition","sex","race","ethnicity")) fit_data[[v]]<-factor(fit_data[[v]])
fit_data$visit<-factor(fit_data$visit,levels=visits)
stopifnot(!anyNA(fit_data[c("visit",fixed)]))
pred<-matrix(1L,ncol(fit_data),ncol(fit_data),dimnames=list(names(fit_data),names(fit_data)))
diag(pred)<-0L
pred[c("visit",fixed),]<-0L
methods<-setNames(rep("",ncol(fit_data)),names(fit_data));methods[outcomes]<-"pmm"
set.seed(123)
imp<-mice(fit_data,m=1,maxit=10,method=methods,predictorMatrix=pred,
          seed=123,printFlag=FALSE)
complete_data<-mice::complete(imp,1)
full[outcomes]<-complete_data[outcomes]
stopifnot(nrow(full)==1680,length(unique(full$subj_num))==120,!anyNA(full[outcomes]))
original_rows<-match(key(raw),key(full))
for(v in outcomes) {
  observed<-!is.na(raw[[v]])
  stopifnot(all(full[[v]][original_rows][observed]==raw[[v]][observed]))
}
write.csv(full,file.path(out,"impt_MICE_CS_full_grid.csv"),row.names=FALSE)
write.csv(data.frame(variable=outcomes,
  missing_before=vapply(fit_data[outcomes],function(x)sum(is.na(x)),integer(1)),
  missing_after=vapply(full[outcomes],function(x)sum(is.na(x)),integer(1))),
  file.path(out,"mice_cs_completion_check.csv"),row.names=FALSE)
events<-imp$loggedEvents
if(is.null(events))events<-data.frame(it=integer(),im=integer(),dep=character(),meth=character(),out=character())
write.csv(events,file.path(out,"mice_cs_logged_events.csv"),row.names=FALSE)
saveRDS(imp,file.path(out,"mice_cs_completion_fit.rds"))
writeLines(capture.output(sessionInfo()),file.path(out,"mice_cs_session_info.txt"))
cat("MICE-CS repaired: 1680 rows, 120 subjects; observed outcomes preserved. Logged events:",nrow(events),"\n")
