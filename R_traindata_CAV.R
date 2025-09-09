#!/usr/bin/Rscript

# Here, I first recapitulate the plot from Trotta (2014), that being MFEden versus length for shuffled sequences of differing GC-content
# I extend the RNA sequences used and the GC% used - Here I will plot MFEden for RNA sequences of 100-2500nt (in 50nt intervals) at GC-contents of 20-80% (in 10% intervals)

# Load packages
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(RColorBrewer)
  library(tidyr)
})

# Define directory
root_dir <- "~/Documents/RNA_structure"


# List all input files
all_files <- list.files(path = root_dir, pattern = "MFEden_gc_CAV_.*\\.tab", recursive = FALSE, full.names = TRUE)


# Read and combine all files by addition of GC_content column
data_list <- lapply(all_files, function(file) {
  df <- read.table(file, header = TRUE, sep = "\t")
  # Extract GC value from the filename using a regular expression
  gc_value <- sub(".*MFEden_gc_CAV_([0-9]+)\\.tab", "\\1", basename(file))
  df$GC_content <- as.numeric(gc_value)
  return(df)
})

for (i in seq_along(data_list)) {
  cat("File:", all_files[i], " - Columns:", ncol(data_list[[i]]), "\n")
}

# Combine all into one data frame
MFEden_df <- do.call(rbind, data_list)

# Identify MFE columns (named "MFE_1", ..., "MFE_50")
mfe_cols <- grep("^MFE_", names(MFEden_df), value = TRUE)

# Add column for SD
MFEden_df <- MFEden_df %>%
  rowwise() %>%
  mutate(
    SD_MFEden = sd(c_across(all_of(mfe_cols)))
  ) %>%
  ungroup()

# Create and assign the plot
p <- ggplot(MFEden_df, aes(x = Length, y = Mean_MFEden, color = factor(GC_content))) +
  geom_point() +
  geom_line() +
  geom_errorbar(aes(ymin = Mean_MFEden - SD_MFEden, ymax = Mean_MFEden + SD_MFEden), width = 0.2) +
  scale_color_brewer(palette = "Dark2") +
  scale_x_continuous(
    breaks = seq(0, 2500, by = 100),
    labels = seq(0, 2500, by = 100)
  ) +
  labs(
    x = "Length (nt)",
    y = "MFEden (kcal/mol)",
    color = "GC%"
  ) +
  theme_minimal()

# Save the plot
ggsave(
  filename = file.path(root_dir, "MFEden_vs_Length_by_GC_CAV.pdf"),
  plot = p,
  width = 8, height = 5, dpi = 300
)

# Next, I need to plot the MFEden versus GC content and fit a model so that we can calculate the expected MFEden

# Convert the dataframe to long format
MFEden_long <- MFEden_df %>%
  pivot_longer(
    cols = starts_with("MFE_"),
    names_to = "Replicate",
    values_to = "MFE_value"
  )

# Now fit the polynomial model to individual MFEden values
model_poly_all <- lm(MFE_value ~ poly(GC_content, 2), data = MFEden_long)
saveRDS(model_poly_all, file = file.path(root_dir, "model_poly_all_CAV.rds"))
summary(model_poly_all)

# Now we have fit the model, we can plot the data
 
# Summarise mean and standard deviation per GC%
average_mfeden_long <- MFEden_long %>%
  group_by(GC_content) %>%
  summarise(
    mean_MFE = mean(MFE_value, na.rm = TRUE),
    sd_MFE = sd(MFE_value, na.rm = TRUE),
    n = n(),
    se_MFE = sd_MFE / sqrt(n)
  )

# Predict across a range of GC_content values
new_GC <- data.frame(GC_content = seq(min(MFEden_long$GC_content), max(MFEden_long$GC_content), length.out = 100))
new_GC$predicted_MFE <- predict(model_poly_all, newdata = new_GC)

# Plot with the SD and polynomial
p2 <- ggplot(average_mfeden_long, aes(x = GC_content, y = mean_MFE)) +
  geom_line(data = new_GC, aes(x = GC_content, y = predicted_MFE), color = "black", linewidth = 0.8) +
  scale_color_brewer(palette = "Dark2") +
  scale_x_continuous(
    breaks = seq(0, 80, by = 10),
    labels = seq(0, 80, by = 10)
  ) +
  geom_point(aes(color = factor(GC_content)), size = 2) +
  geom_errorbar(aes(
    ymin = mean_MFE - sd_MFE,
    ymax = mean_MFE + sd_MFE,
    color = factor(GC_content)  # Match color to points
  ), width = 2) +
  labs(
    x = "GC content (%)",
    y = "MFEden (kcal/mol)",
    color = "GC%"
  ) +
  theme_minimal()


ggsave(
  filename = file.path(root_dir, "MFEden_vs_GC_CAV.pdf"),
  plot = p2,
  width = 8, height = 5, dpi = 300
)
