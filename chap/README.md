# CHAP Period 2 two-cluster GBMT refit

This directory contains the refit scripts, the aggregate analysis summary, the aggregate clinical comparison, and weekly SBP and DBP summaries for weeks shown in the paper. Weekly rows are included when both clusters had at least 20 episodes for the corresponding measure.

Run the refit scripts in an authorized data environment. The study used R 4.6.1 with face 0.1-8, gbmt 0.1.4, haven 2.5.5, ggplot2 4.0.3, and patchwork.

~~~sh
Rscript --vanilla chap/scripts/chap_prepare.R /path/to/chap_period2BP.dta private
Rscript --vanilla chap/scripts/chap_fit.R private
Rscript --vanilla chap/scripts/chap_report.R /path/to/chap_period2BP.dta private private/report
~~~

The report script generates episode-level assignments and a figure with individual measured trajectories. Keep these outputs and the intermediate files in the authorized data environment. The count panel is based on the original four-method CHAP analysis. The clinical summaries and profiles describe the fixed two-cluster GBMT refit.
