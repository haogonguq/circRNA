library(readxl)


excel_path <- "C:/Users/uqhgong1/OneDrive - The University of Queensland/Paper Data/Paper Data/Figure 1. Multi-Omics/B2 SINE/B2_SINE_coordinates.xlsx"

## Read the Excel file (default: first sheet)
df <- read_excel(excel_path)

## Convert to a standard data.frame
df <- as.data.frame(df, stringsAsFactors = FALSE)

## Check column names
print(names(df))


## Detect the gene name column (supports both styles)


if ("gene name" %in% names(df)) {
  gene_col <- "gene name"
} else if ("gene.name" %in% names(df)) {
  gene_col <- "gene.name"
} else {
  stop("Gene name column not found. Expected 'gene name' or 'gene.name'.")
}

## Ensure chromosome column exists
if (!"Chr" %in% names(df)) {
  stop("Column 'Chr' not found in the Excel file.")
}


## Extract all Chr / Start / Stop / Gene pairs
##    Handles Start, Stop, Start.1–Start.9, Stop.1–Stop.9


region_list <- list()
idx <- 1L

for (i_row in seq_len(nrow(df))) {
  gene <- df[i_row, gene_col]
  chr_ <- df[i_row, "Chr"]
  
  ## Equivalent to Python: for i in range(10)
  for (i in 0:9) {
    if (i == 0) {
      start_col <- "Start"
      stop_col  <- "Stop"
    } else {
      start_col <- paste0("Start.", i)
      stop_col  <- paste0("Stop.", i)
    }
    
    ## Process only if both columns exist
    if (start_col %in% names(df) && stop_col %in% names(df)) {
      start_val <- df[i_row, start_col]
      stop_val  <- df[i_row, stop_col]
      
      ## Equivalent to: pd.notna(start) and pd.notna(stop)
      if (!is.na(start_val) && !is.na(stop_val)) {
        region_list[[idx]] <- data.frame(
          Gene  = as.character(gene),
          Chr   = as.character(chr_),
          Start = as.integer(start_val),
          Stop  = as.integer(stop_val),
          stringsAsFactors = FALSE
        )
        idx <- idx + 1L
      }
    }
  }
}

## Combine into a single data.frame
if (length(region_list) > 0) {
  regions_df <- do.call(rbind, region_list)
} else {
  regions_df <- data.frame(
    Gene  = character(0),
    Chr   = character(0),
    Start = integer(0),
    Stop  = integer(0),
    stringsAsFactors = FALSE
  )
}

cat("Extracted intervals:", nrow(regions_df), "\n")
cat("Preview:\n")
print(head(regions_df))


## Generate BED-format lines: Chr <tab> Start <tab> Stop <tab> Gene
############################################################

## Optional: If you want to force "chr1", "chr2", ... uncomment:
## regions_df$Chr <- ifelse(grepl("^chr", regions_df$Chr),
##                          regions_df$Chr,
##                          paste0("chr", regions_df$Chr))

bed_lines <- apply(
  regions_df,
  1,
  function(row) {
    paste(row[["Chr"]], row[["Start"]], row[["Stop"]], row[["Gene"]], sep = "\t")
  }
)


## Write BED file

bed_path <- "C:/Users/uqhgong1/OneDrive - The University of Queensland/Paper Data/Paper Data/Figure 1. Multi-Omics/B2 SINE/B2_regions_mm10.bed"

writeLines(bed_lines, bed_path)

cat("BED file saved to:", bed_path, "\n")
