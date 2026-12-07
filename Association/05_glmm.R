# Author: Lauren Spor
# Date: Nov 19, 2026
# Purpose: Run logistic model for T2D

args <- commandArgs(trailingOnly = T)
trait <- args[1]
model_type <- args[2]
bmi_adj <- if (length(args) >= 3) as.logical (args[3]) else FALSE

library(magrittr, include.only = c("%>%", "%<>%"))
library(tidyverse)
library(stringr)
library(GMMAT)

cat("Trait:", trait, "|Model:", model_type, "|BMI:", bmi_adj, "\n")

# format function
# kinship varlist MUST be in a matrix format
glmm <- function(df, pheno, kinship, model_type, bmi_adj){
  
  # create formula
  covars <- "age_c + age2 + sex + sex_age + sex_age2 + PC1 + PC2 + PC3 + PC4"
  if (bmi_adj) covars <- paste(covars, "+ bmi")
  
  formula <- as.formula(paste0(pheno, " ~ ", covars, "+", model_type))
  
  regression <- glmmkin(formula,
                       data = df,
                       kins = kinship,
                       id = "IID",
                       family = binomial(link = "logit"))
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

n_case <- sum(filt_df[[trait]] == 1)
n_ctrl <- sum(filt_df[[trait]] == 0)

# run regression
my_model <- glmm(filt_df, "t2d", kinship, model_type, bmi_adj)

summary(my_model)

# save model stats
line <- length(my_model$coefficients)
beta  <- my_model$coefficients[[line]]
se    <- sqrt(diag(my_model$cov))[[line]]

z <- beta / se

output <- data.frame(
  Trait = trait,
  n = nrow(filt_df),
  n_case = n_case,
  n_ctrl = n_ctrl,
  Model = model_type,
  BMI_adj = bmi_adj,
  B = beta,
  OR = exp(beta),
  L_CI = exp(beta - qnorm(0.975) * se),
  U_CI = exp(beta + qnorm(0.975) * se),
  p_value = pchisq(z^2, df = 1, lower.tail = FALSE)
)
out_name <- paste0(trait, "_results.csv")

# save output
write.table(output, out_name,
            sep = ",", row.names = F,
            col.names = !file.exists(out_name),
            append = file.exists(out_name))

saveRDS(my_model, paste0("rds_files/", trait, "_", model_type, "_", 
                         ifelse(bmi_adj, "bmi", "base"),".rds"))

cat("Completed script for", trait, model_type, bmi_adj, "\n")

