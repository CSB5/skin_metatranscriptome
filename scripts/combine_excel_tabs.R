library(readxl)
library(openxlsx)
library(tidyverse)

# List all Excel files
files <- list.files(path = "../data/source_data/compiled/supp_fig_source_data/", pattern = "\\.xlsx$", full.names = TRUE)

#Reorder the list of files such that S10 comes after S9...
fig_nums <- as.numeric(gsub(".*FigS([0-9]+)\\.xlsx$", "\\1", files))
files_sorted <- files[order(fig_nums)]
print(files_sorted)

# Create a new workbook
merged_wb <- createWorkbook()

for (file in files_sorted) {
  sheets <- excel_sheets(file)
  
  for (sheet in sheets) {
    data <- read_excel(file, sheet = sheet)
    # Optionally rename to avoid duplicate sheet names
    sheet_name <- paste0(basename(tools::file_path_sans_ext(file)), "_", sheet) %>% 
      gsub(pattern="Chia_SourceData_", replacement="", .)
    addWorksheet(merged_wb, sheetName = sheet_name)
    writeData(merged_wb, sheet = sheet_name, x = data)
  }
}

# Save the merged file
saveWorkbook(merged_wb, "../data/source_data/compiled/supp_fig_source_data/chia_SourceData_Fig_Supp.xlsx", overwrite = TRUE)
