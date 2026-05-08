#if not installed, use the install packages line
install.packages(" ")

#chromatographR is best downloaded directly from the git source directory (Bass, 2023)
install.packages("remotes")
remotes::install_github("https://github.com/ethanbass/chromatographR/")

#library all packages
library(chromatographR)
library(ggplot2)
library(ggpubr)
library(tidyverse)
library(dplyr)
library(naivebayes)
library(caret)
library(sgolay)
library(mltools)
library(gridExtra)
library(patchwork)
library(wavethresh)

#establish your pathway where you have saved all of your raw data files. make sure they are saved as AGILENT.D
working_path <- "D:/Salix S2N" # path to parent directory
conc_factor <- 200/3

results_path  <- "Results" #path to results folder
folders <- list.files(path = results_path, full.names = TRUE)
dat <- read_chroms(folders, format_in = "chemstation_uv")


#set your desired wavelength range (should be equal to whatever the range was set to on the HPLC-DAD with the correct scan window)
wavelengths <- seq(190, 900, by = 5)

#preprocess the data, acts as an initial baseline correction
dat.pr <- preprocess(dat, p = 0.001, lambda = 1e5)

#plot_chroms(dat.pr, lambdas = 210) #view initial baseline correction, if desired

#Chromatogram Alignment
warping.models <- correct_rt(dat.pr, alg = "ptw", what = "models", lambdas = wavelengths, maxshift = 100) #initially filter out bad models
matplot(sapply(warping.models, function(x) x$warp.coef[1]))
bad <- which(sapply(warping.models, function(x) x$warp.coef) < -10)
bad


#should there be any poorly fitting models, remove those variables from the preprocessed vector
if (length(bad) > 0) {
  dat.pr.bad.rm <- dat.pr[-bad]
} else {
  dat.pr.bad.rm <- dat.pr
}

#correct retention times without bad samples 
warp_good <- correct_rt(chrom_list = dat.pr.bad.rm, alg = "ptw", lambdas = wavelengths, what = "corrected.values", maxshift = 125) 

#plot_chroms(warp_good, lambdas = 210)


#create a peak landscape folder
folder_path <- "Sample_Landscape"

if (!dir.exists(folder_path)) {
  dir.create(folder_path)
  cat("Folder '", folder_path, "' created.\n")
} else {
  cat("Folder '", folder_path, "' already exists.\n")
}

landscape_path <- normalizePath(folder_path)

setwd(landscape_path)

#extract the absorption landscape for each sample
for (i in 1:length(warp_good)){
  landscape = t(as.data.frame(warp_good[i]))
  file_name <- paste0(names(warp_good)[i], ".csv")
  write.csv(landscape, file_name)
  
}


#return to origional working directory
setwd(working_path)

#extract the peak areas from the aligned matrix using an exponential-gaussian hybrid function
pks_egh_good <- get_peaks(warp_good, lambdas = wavelengths, sd.max=40, fit="egh")

plot(pks_egh_good) #view the resulting integrated chromatogram (if needed)

#construct peaktable and attach meta data
peak_table_good <- get_peaktable(pks_egh_good, hmax= .2)
Peak_table_filtered <- filter_peaktable(peak_table_good, min_value = 0.03, what = "median") #filter out erroneous peaks (any peak where the median absorbance is 1)
Peak_table_filtered <- attach_ref_spectra(Peak_table_filtered, ref = "max.int") #reference absorbance spectra (for combining peaks)

weights <- read.csv("Salix.Weights.csv")

Peak_table_filtered <- attach_metadata(Peak_table_filtered, metadata = weights, column = "Sample")
Peak_table_normalized <- normalize_data(peak_table = Peak_table_filtered, column = "Weight")


#combine homologous peaks
Pk_combined <- combine_peaks(Peak_table_filtered, tol = 0.05, min.cor = 0.9, choose = "max")


#extract and save necessary data
PeakTable <-Pk_combined$tab 
Rts <- Pk_combined$pk_meta[3, ] #pulls out retention times

FinalPeaks <- conc_factor*PeakTable

peaks <- colnames(Rts)

Retention <- as.numeric(Rts[1, ])
Retention


colnames(FinalPeaks) <- Retention

FinalPeaks

#add retention times to the peak table

# Identify all column names that are duplicated
duplicate_cols <- unique(colnames(FinalPeaks)[duplicated(colnames(FinalPeaks))])

# Remove all columns with duplicated names
df_clean <- FinalPeaks[, !(colnames(FinalPeaks) %in% duplicate_cols), drop = FALSE]

write.csv(df_clean, "Salix_PeakTable.csv") #change name to something that is relevent to your study, keep the "_PeakTable.csv


################################################################################

######## Peak Picking Algorithm ########

################################################################################

 
#extract all files that correspond to each sample's "peak landscape"
csv_files <- list.files(landscape_path, pattern = "\\.csv$", full.names = TRUE)
data_list <- lapply(csv_files, read.csv, stringsAsFactors = FALSE) 
file_names <- tools::file_path_sans_ext(basename(csv_files))

names(data_list) <- file_names

# Clean datasets based on reference row (retention times)

ref_df <- colnames(df_clean)

df_clean

col_names_to_keep <- as.character(ref_df)
col_names_to_keep <- trimws(col_names_to_keep)
col_names_to_keep <- col_names_to_keep[!is.na(col_names_to_keep)]
col_names_to_keep <- paste0("X", col_names_to_keep)
cat("\nGuide row column names to keep:\n")
print(col_names_to_keep)

#Clean each dataset by keeping only the columns found in the PeakTable (integrated retention times)

data_list <- lapply(data_list, function(df) {
  colnames(df) <- as.character(colnames(df))
  df
})

cleaned_list <- lapply(names(data_list), function(set_name) {
  df <- data_list[[set_name]]
  
  # create missing columns with NA
  missing_cols <- setdiff(col_names_to_keep, colnames(df))
  if (length(missing_cols) > 0) {
    df[missing_cols] <- NA
  }
  
  # reorder columns to match reference
  df <- df[, col_names_to_keep, drop = FALSE]
  
  return(df)
})

names(cleaned_list) <- names(data_list)

# Remove the guide row and convert rest to numeric 
ref_numeric <- df_clean
ref_numeric[] <- lapply(ref_numeric, function(x) as.numeric(as.character(x)))

colnames(ref_numeric) <-  col_names_to_keep

# For each peak, find row with max value
max_rows <- sapply(ref_numeric, function(col) {
  rownames(ref_numeric)[which.max(col)]
})

# Extract matching column from matching dataset 
n_rows <- nrow(cleaned_list[[1]])

final_columns <- vector("list", length(col_names_to_keep))
names(final_columns) <- col_names_to_keep

for (col_name in col_names_to_keep) {
  
  dataset_name <- max_rows[[col_name]]
  
  if (!is.null(dataset_name) && dataset_name %in% names(cleaned_list)) {
    
    cleaned_df <- cleaned_list[[dataset_name]]
    final_columns[[col_name]] <- cleaned_df[[col_name]]
    
  } else {
    
    final_columns[[col_name]] <- rep(NA, n_rows)
    warning(paste("Dataset for", col_name, "not found. Filling NA."))
    
  }
}


final_columns <- final_columns[sapply(final_columns, length) > 0]


# Combine into final data.frame ----
final_df <- as.data.frame(final_columns)

setwd(working_path)

# ---- Step 7: Curate Data ----
Lambdas <- wavelengths #replace sequence and step with what was collected in the given study

MaxAbsorbances <- t(final_df)

peaks <-  colnames(df_clean)[colnames(df_clean) %in% rownames(MaxAbsorbances)]

colnames(MaxAbsorbances) <- wavelengths

CompleteAbsorbances <- cbind(peaks, MaxAbsorbances)

write.csv(CompleteAbsorbances, "Salix_MaxAbsorbances.csv") #change name to something relevent to study, but keep the _MaxAbsorbances the same

##################################################################################

######## Sample Data and Library Normalization

#################################################################################

# Folder where results are stored
results_folder <- working_path

# File name
file_name <- "Salix_MaxAbsorbances.csv"

# Combine folder and file name into a full path
path_to_absorbances <- paste0(results_folder, "/", file_name)

#collect necessary data for clustering
Library <- read.csv("Absorbance_StandardLibrary.csv", header = T) #library data
RealAbsorbances <- read.csv(file = path_to_absorbances, header = T) #sample data

#construct the model for the library to be used for classifications on the sample data
Cleaned_Lib <- Library[, -c(1:3, 5)] #keeps only the "short class" column
#Cleaned_Lib <- Cleaned_Lib[, c(1:83)] #extracts only the wavelengths from 195:600

#min-max scale to ensure each absorbance spectra is bounded from 0 to 1
SmoothedNorm_Lib <- as.data.frame(Cleaned_Lib[, -1]) %>%
  rowwise() %>%
  mutate(across(everything(), ~ (.x - min(c_across(everything()), na.rm = TRUE)) /
                  (max(c_across(everything()), na.rm = TRUE) - min(c_across(everything()), na.rm = TRUE)))) %>%
  ungroup()
  


#Savynsky Golay Smoothing
norm_data_lib <- as.matrix(SmoothedNorm_Lib)
my_filter = 3
Smoothed_Lib <- sgolayfilt(norm_data_lib, p = my_filter, n = my_filter + 3 - my_filter%%2, m = 0, ts = 1)


#min-max scale to ensure each absorbance spectra is bounded from 0 to 1 for Sample Data
SmoothedNorm_Samp <- as.data.frame(RealAbsorbances[, -c(1)]) %>%
  rowwise() %>%
  mutate(across(everything(), ~ (.x - min(c_across(everything()), na.rm = TRUE)) /
                  (max(c_across(everything()), na.rm = TRUE) - min(c_across(everything()), na.rm = TRUE)))) %>%
  ungroup()


#Savynsky Golay Smoothing for Sample Data
norm_data_Samp <- as.matrix(SmoothedNorm_Samp)
my_filter = 3
Smoothed_Samp <- sgolayfilt(norm_data_Samp, p = my_filter, n = my_filter + 3 - my_filter%%2, m = 0, ts = 1)

# Conceptual workflow using biwavelet

# 1. Compute wavelet spectra for each sample
extract_wavelet_features <- function(spectra_matrix, wavelet="la8") {
  
  spectra_matrix <- as.matrix(spectra_matrix)
  n_samples <- nrow(spectra_matrix)
  
  feature_list <- list()
  
  for (i in 1:n_samples) {
    
    spectrum <- as.numeric(spectra_matrix[i, ])
    
    # wavethresh requires length = power of 2
    n <- length(spectrum)
    next_pow2 <- 2^ceiling(log2(n))
    
    if (n != next_pow2) {
      spectrum <- c(spectrum, rep(0, next_pow2 - n))
    }
    
    # Perform discrete wavelet transform
    wt <- wd(spectrum, filter.number=8, family="DaubLeAsymm")
    
    n_levels <- wt$nlevels
    
    energy <- numeric(n_levels)
    mean_coef <- numeric(n_levels)
    var_coef <- numeric(n_levels)
    
    # Extract features per scale
    for (lvl in 0:(n_levels-1)) {
      
      coef <- accessD(wt, lvl)
      
      energy[lvl+1] <- sum(coef^2)
      mean_coef[lvl+1] <- mean(coef)
      var_coef[lvl+1] <- var(coef)
    }
    
    features <- c(energy, mean_coef, var_coef)
    
    feature_list[[i]] <- features
  }
  
  feature_matrix <- do.call(rbind, feature_list)
  
  colnames(feature_matrix) <- c(
    paste0("energy_L", 1:n_levels),
    paste0("mean_L", 1:n_levels),
    paste0("var_L", 1:n_levels)
  )
  
  return(feature_matrix)
}

# ---------------------------
# RUN FEATURE EXTRACTION
# ---------------------------

wave_features <- extract_wavelet_features(Smoothed_Lib)
wave_features_cleaned <- wave_features[, -c(17)]
final_wavefeatures <- cbind(Library$Short_Class, wave_features_cleaned)
colnames(final_wavefeatures)[1] <- "Known_Class"

wave_features_samp <- extract_wavelet_features(Smoothed_Samp)
wave_features_cleaned_samp <- wave_features_samp[, -c(17)]
final_wavefeatures_samp <-  wave_features_cleaned_samp



#####################################################################################


####### Naive Bayes Classification Proceedure ###############

#####################################################################################
TestingData_Library <- as.data.frame(final_wavefeatures)
colnames(TestingData_Library)[1] <- "Known_Class"

NumericSmoothed <-TestingData_Library[, -1] %>%
  mutate(across(where(is.character), as.numeric))
NumericSmoothed <- cbind(TestingData_Library$Known_Class, NumericSmoothed)

colnames(NumericSmoothed)[1] <- "Known_Class"

#Perform LOOCV On the Library Data to Assess Model Variability
n <- nrow(NumericSmoothed)

# Storage vectors
loocv_accuracy <- numeric(n)
predicted_removed <- character(n)
actual_removed <- as.character(Library$Short_Class)

#LOOCV Proceedure
for (i in 1:n) {
  
  # Split data
  train_data <- NumericSmoothed[-i, ]
  test_data <- NumericSmoothed[i, , drop = FALSE]
  
  train_x <- as.matrix(train_data[, -1])
  train_y <- as.factor(train_data$Known_Class)
  
  # Train model
  gnb_model <- naive_bayes(
    x = train_x,
    y = train_y,
    usekernel = TRUE,
    usepoisson = FALSE,
    #laplace = 0.5
  )
  
  # Predict training data to compute model accuracy
  train_predictions <- predict(
    gnb_model,
    newdata = train_x,
    type = "class"
  )
  
  train_conf_matrix <- table(
    predicted = train_predictions,
    actual = train_y
  )
  
  loocv_accuracy[i] <- sum(diag(train_conf_matrix)) / sum(train_conf_matrix)
  
  # Predict the removed sample
  test_x <- as.matrix(test_data[, -1])
  
  predicted_removed[i] <- as.character(predict(
    gnb_model,
    newdata = test_x,
    type = "class"
  ))
}

# Confusion matrix of LOOCV predictions
confusion_matrix <- table(
  predicted = predicted_removed,
  actual = actual_removed
)
print(confusion_matrix)
# function to calculate all metrics needed for model testing purposes
calculate_multiclass_metrics <- function(cm) {
  n_classes <- nrow(cm)
  metrics <- data.frame(Class = character(n_classes),
                        TP = numeric(n_classes),
                        TN = numeric(n_classes),
                        FP = numeric(n_classes),
                        FN = numeric(n_classes),
                        stringsAsFactors = FALSE)
  
  for (i in 1:n_classes) {
    # True Positives (TP): Diagonal elements (correct predictions for the class)
    TP <- cm[i, i]
    
    # False Negatives (FN): Sum of the current row (actual instances of class i) minus TP
    FN <- sum(cm[i, ]) - TP
    
    # False Positives (FP): Sum of the current column (predicted as class i) minus TP
    FP <- sum(cm[, i]) - TP
    
    # True Negatives (TN): Sum of all elements minus TP, FN, and FP
    TN <- sum(cm) - TP - FN - FP
    
    metrics[i, "Class"] <- rownames(cm)[i]
    metrics[i, "TP"] <- TP
    metrics[i, "TN"] <- TN
    metrics[i, "FP"] <- FP
    metrics[i, "FN"] <- FN
   
  }
  
  return(metrics)
}

# Calculate and print the metrics
per_class_metrics <- calculate_multiclass_metrics(confusion_matrix)
print(per_class_metrics)


# Store results for each LOO Iteration
loocv_results <- data.frame(
  Sample = 1:n,
  Actual_Class = actual_removed,
  Predicted_Class = predicted_removed,
  Model_Accuracy = loocv_accuracy
)

LOOCV_Model_Metrics <- data.frame(
  Recall <- sum(per_class_metrics$TP)/(sum(per_class_metrics$TP) + sum(per_class_metrics$FN)),
  Precision <- sum(per_class_metrics$TP)/(sum(per_class_metrics$TP) + sum(per_class_metrics$FP)),
  Specif <- sum(per_class_metrics$TN)/(sum(per_class_metrics$TN) + sum(per_class_metrics$FP)),
  Acc <- sum(per_class_metrics$TP + per_class_metrics$TN)/(sum(per_class_metrics$TP) + sum(per_class_metrics$FN) + sum(per_class_metrics$TN) + sum(per_class_metrics$FP)),
  Avg_Acc <- mean(loocv_results$Model_Accuracy),
  MCC <- mcc(preds = as.factor(loocv_results$Predicted_Class), actual = as.factor(loocv_results$Actual_Class)),
  Fmeasure <- 2*(Precision*Recall)/(Precision + Recall)
)



#Run Naive Bayes Clustering Model on the Sample Data
Sample_Data <- as.data.frame(final_wavefeatures_samp)
colnames(Sample_Data) <- colnames(NumericSmoothed[, -1])
rownames(Sample_Data) <- RealAbsorbances$X

#initially test model to confirm it can make strong clusters using the entire library
gnb_model_use <- naive_bayes(Known_Class ~ ., data = NumericSmoothed, usekernel = TRUE, usepoisson = FALSE)

library_predictions <- predict(gnb_model_use, data = NumericSmoothed)

confusion_matrix_library <- table(predicted = library_predictions, actual = NumericSmoothed$Known_Class)
print(confusion_matrix_library)


# Calculate and print the metrics
per_class_metrics_library <- calculate_multiclass_metrics(confusion_matrix_library)
print(per_class_metrics_library)


# Store results for each LOO Iteration
library_results <- data.frame(
  Sample = 1:n,
  Actual_Class = actual_removed,
  Predicted_Class = predicted_removed,
  Model_Accuracy = loocv_accuracy
)

library_Model_Metrics <- data.frame(
  Recall <- sum(per_class_metrics_library$TP)/(sum(per_class_metrics_library$TP) + sum(per_class_metrics_library$FN)),
  Precision <- sum(per_class_metrics_library$TP)/(sum(per_class_metrics_library$TP) + sum(per_class_metrics_library$FP)),
  Specif <- sum(per_class_metrics_library$TN)/(sum(per_class_metrics_library$TN) + sum(per_class_metrics_library$FP)),
  Acc <- sum(per_class_metrics_library$TP + per_class_metrics_library$TN)/(sum(per_class_metrics_library$TP) + sum(per_class_metrics_library$FN) + sum(per_class_metrics_library$TN) + sum(per_class_metrics_library$FP)),
  MCC <- mcc(preds = as.factor(library_results$Predicted_Class), actual = as.factor(library_results$Actual_Class)),
  Fmeasure <- 2*(Precision*Recall)/(Precision + Recall)
)




colnames(final_wavefeatures_samp) <- colnames(NumericSmoothed[, -1])


#use model to make predictions on the sample data
data_predictions <- predict(gnb_model_use, newdata = final_wavefeatures_samp, type = "class")

RTs <- RealAbsorbances$X

Classified_Smoothed_RealData <- cbind(data_predictions, RTs, as.data.frame(Smoothed_Samp))
colnames(Classified_Smoothed_RealData)[2] <- "RTs"


write.csv(Classified_Smoothed_RealData, "Salix_Classified_Smoothed.csv") #change to something relevent to your data, but keep Classified_Smoothed.csv the same

Grouped_Absorbances <- Classified_Smoothed_RealData[, -2]
Grouped_Absorbances$data_predictions <- as.character(Grouped_Absorbances$data_predictions)
rownames(Grouped_Absorbances) <- RealAbsorbances$X


get_collumn  <- "data_predictions"

grouped_list <- split(Grouped_Absorbances, Grouped_Absorbances[[get_collumn]])


# Create empty list to store plots
plot_list <- list()

# Open PDF device
pdf("Salix_MeanClusterAbsorbances.pdf")

Lambdas <- seq(190, 900, by = 5)

# Loop over each group in grouped_list
for (g in names(grouped_list)) {
  
  # Extract current group
  Cluster <- grouped_list[[g]]
  
  
  transposed_df <- t(Cluster[, -c(1)])
  all <- as.data.frame(cbind(Lambdas, transposed_df))
  
  newdata <- reshape::melt(all, id.vars = "Lambdas")
  
  # Prepare data (adjust column indices if needed)
  ScaledClust <- as.data.frame(cbind(newdata[, 1], newdata[, 3]))
  colnames(ScaledClust) <- c("Lambda", "Absorbance")
  ScaledClust$Lambda <- as.numeric(ScaledClust$Lambda)
  ScaledClust$Absorbance <- as.numeric(ScaledClust$Absorbance)
  
  
  Cluster_Train <- ScaledClust
  
  # Define polynomial degrees
  degrees <- 1:25
  rmse_values <- numeric(length(degrees))
  
  # Cross-validation loop
  for (i in seq_along(degrees)) {
    
    degree <- degrees[i]
    formula <- as.formula(
      paste("Absorbance ~ poly(Lambda,", degree, ")")
    )
    
    train_control <- trainControl(method = "cv", number = 10)
    
    model <- train(
      formula,
      data = Cluster_Train,
      method = "lm",
      trControl = train_control,
      metric = "RMSE"
    )
    
    rmse_values[i] <- model$results$RMSE
  }
  
  # Best polynomial degree
  best_degree <- degrees[which.min(rmse_values)]
  
  # Create plot
  Cluster_plot <- ggplot(ScaledClust, aes(x = Lambda, y = Absorbance)) +
    geom_smooth(method = "lm",
                formula = y ~ poly(x, best_degree),
                se = TRUE,
                color = "red") +
    theme_bw() +
    theme(plot.title = element_text(color = "blue", face = "bold")) +
    ggtitle(
      paste("Cluster:", g),
      subtitle = paste0(best_degree,
                        " degree polynomial | N = ",
                        nrow(ScaledClust) / length(Lambdas))
    )
  
  # Store plot in list
  plot_list[[g]] <- Cluster_plot
  
  # Print plot to PDF
  print(Cluster_plot)
}

# Close PDF device
dev.off()

groups <- unique(Classified_Smoothed_RealData$data_predictions)

# x-axis wavelengths
x_vals <- Lambdas

# number of spectral columns
n_spec <- length(x_vals)

groups <- unique(Classified_Smoothed_RealData$data_predictions)
for (g in groups) {
  
  # subset rows belonging to this group
  df_g <-Grouped_Absorbances[
    Grouped_Absorbances == g, ]
  
  if(nrow(df_g) == 0) next
  
  # assume spectral data are the LAST columns
  spec_data <- df_g[, (ncol(df_g)-n_spec+1):ncol(df_g)]
  
  plots <- lapply(seq_len(nrow(spec_data)), function(i) {
    
    y_vals <- as.numeric(spec_data[i, ])
    
    plot_df <- data.frame(
      x = x_vals,
      y = y_vals,
      row_id = rownames(df_g)[i]
    )
    
    ggplot(plot_df, aes(x = x, y = y)) +
      geom_line(linewidth = 0.7) +
      labs(title = paste("RT:", plot_df$row_id[1])) +
      theme_minimal()
  })
  
  # split plots into groups of 10 per page
  plot_pages <- split(plots, ceiling(seq_along(plots) / 10))
  
  pdf(paste0(g, "WaveletTransform.pdf"), width = 10, height = 8)
  
  for(page in plot_pages){
    combined <- wrap_plots(page, ncol = 2, nrow = 5)  # 10 plots per page
    print(combined)
  }
  
  dev.off()
  
}



CompleteTab <- rbind(as.character(data_predictions) ,df_clean)
rownames(CompleteTab)[1] <- "Class"

write.csv(CompleteTab, "Salix_PeakTable_Final.csv")


#observe chromatogram locations of predicted classes, repeat for as many classes as were detected
#options are: alkaloid, terpenoid, flavonoid, NFP, phenolic acid, and fatty acid

files <- list.files(landscape_path, pattern="\\.csv$", full.names = TRUE)

mat_list <- lapply(files, function(f) {
  m = as.matrix(read.csv(f, header=FALSE))
}) 

arr <- simplify2array(mat_list)
overlay <- apply(arr, c(1,2), mean)

if(length(mat_list) == 1){
  overlay <- mat_list[[1]]
} else {
  arr <- simplify2array(mat_list)
  overlay <- apply(arr, c(1,2), mean)
}

x <- 1:ncol(overlay)
y <- 1:nrow(overlay)

class <- Final_PeakTable[c(1:2),] %>%

filled.contour(
  x, y, overlay,
  color.palette = terrain.colors,
  plot.axes = {
    axis(1)
    axis(2)
    
    # add vertical lines
    abline(v = x_lines, col = "red", lwd = 2)
  }
)
