# Covariate-scaling fixture

45 genes of 683 GTEx v11 thyroid samples (open-access gene counts), with sample
names replaced by numbers. The design has an intercept, eleven indicator
columns, RIN (`c12`), ischemic time in minutes (`c13`) and sex (`label`). Size
factors come from the full data. The genes include seven whose dispersion search
overshoots with standardized covariates and nine that leave IRLS for the bounded
optimizer.
