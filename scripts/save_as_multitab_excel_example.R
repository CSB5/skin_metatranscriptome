files <- list.files( 
  path = "../data/source_data/", 
  pattern = "Chia_SourceData_FigS14[a-zA-Z]*",
  full.names = TRUE 
)

# Read all files and name them using file names (without extensions)
named_tabs <- setNames(
  lapply(files, read_tsv),
  tools::file_path_sans_ext(basename(files))
)

# Save to Excel with one tab per file
write_xlsx(named_tabs, "../data/source_data/compiled/Chia_SourceData_FigS14.xlsx")
