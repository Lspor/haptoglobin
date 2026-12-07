# Author: Lauren Spor
# Date: June 17 2026
# Purpose: Run lmekin LMM efficiently/in parallel

args <- commandArgs(trailingOnly = T)
trait <- args[1]
model_type <- args[2]
inv <- as.logical(args[3])
bmi_adj <- if (length(args) >= 4) as.logical (args[4]) else FALSE

library(magrittr, include.only = c("%>%", "%<>%"))
library(tidyverse)
library(stringr)
library(coxme)

cat("Trait:", trait, "|Model:", model_type, "|INT:", inv, "|BMI:", bmi_adj, "\n")

# format function
# kinship varlist MUST be in a matrix format
lmm <- function(df, pheno, kinship, model_type, bmi_adj){
  
  # create formula
  covars <- "age_c + age2 + sex + sex_age + sex_age2 + PC1 + PC2 + PC3 + PC4"
  if (bmi_adj) covars <- paste(covars, "+ bmi")
  
  formula <- as.formula(paste0(pheno, " ~ ", covars, "+ (1 | IID) + ", model_type))
  
  regression <- lmekin(formula,
                       data = df,
                       varlist = kinship,
                       method = "ML")
  return(regression)
}

# load data
kinship <- get(load("kinship.RData"))
affy <- data.table::fread("pheno.csv", header = T)

# filter dataframe & create covars
filt_df <- affy %>% 
  filter(!is.na(.data[[trait]])) %>% 
  { if (bmi_adj) filter(., !is.na(bmi)) else .} %>% 
  mutate(age_c = age - mean(age),
              age2 = age_c*age_c,
              sex_age = sex *age_c,
              sex_age2 = sex * age2)

# subset to relevant ids
ids <- filt_df$IID
kinship <- kinship[ids, ids]

# convert back to matrix
kinship <- as.matrix(kinship)

# print number of participants
length(ids)
nrow(filt_df)

# inverse normalize if appropriate before running regression
if (inv == T){
  filt_df$int <- RNOmni::RankNorm(filt_df[[trait]])
  my_model <- lmm(filt_df, "int", kinship, model_type, bmi_adj)
} else {
  my_model <- lmm(filt_df, trait, kinship, model_type, bmi_adj)
}

my_model

# save model stats
line <- length(my_model$coefficients$fixed)
beta  <- my_model$coefficients$fixed[[line]]
se    <- sqrt(diag(my_model$var))[[line]]

z <- beta / se

output <- data.frame(
  Trait = trait,
  n = nrow(filt_df),
  Model = model_type,
  INT = inv,
  BMI_adj = bmi_adj,
  B = beta,
  L_CI = beta - qnorm(0.975) * se,
  U_CI = beta + qnorm(0.975) * se,
  p_value = pchisq(z^2, df = 1, lower.tail = FALSE)
)
out_name <- paste0(trait, "_results.csv")


# save output
write.table(output, out_name,
            sep = ",", row.names = F,
            col.names = !file.exists(out_name),
            append = file.exists(out_name))


saveRDS(my_model, paste0("rds_files/", trait, "_", model_type, "_", 
            ifelse(inv, "int", "base"), ifelse(bmi_adj, "bmi", "base"),".rds"))

cat("Completed script for", trait, model_type, inv, bmi_adj, "\n")
