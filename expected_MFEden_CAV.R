#!/usr/bin/env Rscript

# Load required libraries
suppressPackageStartupMessages({
    library(dplyr)
})


# Define the function
predict_MFEden <- function(gc_percent) {
  specific_GC <- data.frame(GC_content = gc_percent)
  predicted_value <- predict(model_poly_all, newdata = specific_GC)
  return(predicted_value)
}

# Load your model (this assumes you have saved your model previously)
# Use the correct path to your saved model file
model_poly_all <- readRDS(file.path(root_dir, "model_poly_all_CAV.rds"))

# Read command-line argument (e.g., 55)
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  stop("Please provide a GC% value as a command-line argument.")
}

# Convert to numeric
gc_input <- as.numeric(args[1])

# Predict
prediction <- predict_MFEden(gc_input)

# Print result
cat(sprintf("%.6f\n", prediction))
