############################################################
# Senegal MDA trial transportability

# Compile bootstrap results for each GID4
############################################################
rm(list=ls())
source(paste0(here::here(), "/0-config.R"))

##############################################
##############################################
# Documentation: process_rds_files_list
# Usage: process_rds_files(year)
# Description: Process bootstrap RDS files and save as list of individual BS results
# storing the data, counting non-NA values in DR2_reduction,
# and saving the results.

# Args/Options:
# year: a string specifying the year to process (e.g., "2021" or "2022")

# Returns: None
# Output:
# - Saves a list of data objects as an RDS file named "individual_BS_list<year>.RDS"
# - Saves a list of non-NA counts as an RDS file named "individual_BS_non_na_counts_<year>.RDS"
# Both output files are saved in the directory specified by dir_path

process_rds_files_list <- function(year) {
  # Construct the correct path and pattern
  dir_path <- file.path(data_path, "Bootstrap", year)
  if(year=="2021") file_pattern <- "^DR2_GID4_BS_list_.*\\.RDS$"
  if(year=="2022") file_pattern <- paste0("^DR2_GID4_BS_list_.*_", year, "\\.RDS$")

  # Get list of files starting with "DR2_GID4_BS_list_" and ending with the appropriate pattern
  file_list <- list.files(path = dir_path,
                          pattern = file_pattern,
                          full.names = TRUE)

  # Check if any files were found
  if (length(file_list) == 0) {
    stop(paste("No files found matching the pattern in", dir_path))
  }

  # Initialize empty lists to store data and NA counts
  data_list <- list()
  non_na_count_list <- list()

  # Loop through each file, read it, and store in the lists
  for (file in file_list) {
    data <- readRDS(file)
    file_name <- basename(file)
    data_list[[file_name]] <- data

    # Calculate and store the number of NA values in DR2_reduction
    non_na_count <- sum(!is.na(data$DR2_reduction))
    non_na_count_list[[file_name]] <- non_na_count
  }

  # Save the list of data objects
  data_output_file <- file.path(dir_path, paste0("individual_BS_list", year, ".RDS"))
  saveRDS(data_list, file = data_output_file)

  # Save the list of NA counts
  non_na_count_output_file <- file.path(dir_path, paste0("individual_BS_non_na_counts_", year, ".RDS"))
  saveRDS(non_na_count_list, file = non_na_count_output_file)

}

##############################################
##############################################
# Documentation: process_rds_files_df
# Usage: process_rds_files(folder_path)
# Description: Process bootstrap RDS files and save as data frame
# extracting labels from file names, adding labels to the data,
# and combining all data into a single data frame.

# Args/Options:
# folder_path: a string specifying the path to the folder containing the RDS files

# Returns: A data frame combining all processed RDS files, with an added 'label' column

# Output: None (function returns the combined data frame)

process_rds_files_df <- function(folder_path) {
  # Get a list of all files in the folder that match the pattern
  file_list <- list.files(path = folder_path,
                          pattern = "^DR2_GID4_BS_table_SEN\\.",
                          full.names = TRUE)

  # Create an empty list to store the data
  data_list <- list()

  # Loop through each file, read it, add label, and store in the list
  for (file in file_list) {
    print(file)
    data <- readRDS(file)

    # Extract the label from the file name
    label <- sub(".*SEN\\.(.*)\\.RDS$", "\\1", basename(file))
    label <- paste0("SEN.", label)
    if(length(grep("2022", label))>0) label <- gsub("_2022", "", label)

    # Add the label column
    data$label <- label

    data_list[[basename(file)]] <- data
  }

  # Combine all data frames in the list
  combined_data <- do.call(rbind, data_list)

  # Return a list containing the combined data and file names
  return(combined_data)
}

# save individual bootstrap reps as list
process_rds_files_list(year="2021")
process_rds_files_list(year="2022")

# compile individual bootstrap in a data frame
bs_2021 <- process_rds_files_df(folder_path = paste0(data_path, "/Bootstrap/2021"))
bs_2022 <- process_rds_files_df(folder_path = paste0(data_path, "/Bootstrap/2022"))

rownames(bs_2021) <- NULL
rownames(bs_2022) <- NULL

saveRDS(bs_2021, file = paste0(data_path, "/Bootstrap/2021_combined.RDS"))
saveRDS(bs_2022, file = paste0(data_path, "/Bootstrap/2022_combined.RDS"))
