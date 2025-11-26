
library(writexl)


fasta_path <- "C:\\Users\\uqhgong1\\OneDrive - The University of Queensland\\Paper Data\\Paper Data\\Figure 1. Multi-Omics\\B2 SINE\\B2 SINE bedtool getfasta.fasta"



lines <- readLines(fasta_path)

records <- list()
current_id  <- NULL
current_seq <- character(0)

for (line in lines) {
  if (startsWith(line, ">")) {
    if (!is.null(current_id)) {
      records[[length(records) + 1]] <- list(
        Sequence_ID = current_id,
        Sequence    = toupper(paste(current_seq, collapse = ""))
      )
    }
    current_id  <- substring(line, 2)
    current_seq <- character(0)
  } else {
    current_seq <- c(current_seq, gsub("\\s+", "", line))
  }
}

if (!is.null(current_id)) {
  records[[length(records) + 1]] <- list(
    Sequence_ID = current_id,
    Sequence    = toupper(paste(current_seq, collapse = ""))
  )
}


record_df <- do.call(
  rbind,
  lapply(records, as.data.frame, stringsAsFactors = FALSE)
)

## search target sequence
targets <- list(
  "GGTGGT" = "ACCACC",
  "GTGGC"  = "GCCAC"
)

matches <- list()

for (i in seq_len(nrow(record_df))) {
  seq_id   <- record_df$Sequence_ID[i]
  sequence <- record_df$Sequence[i]
  
  for (pattern in names(targets)) {
    revcomp <- targets[[pattern]]
    
    ## forward（+ chain）
    pos_plus <- gregexpr(pattern, sequence, fixed = TRUE)[[1]]
    if (pos_plus[1] != -1) {
      for (p in pos_plus) {
        start0 <- p - 1                               
        end0   <- start0 + nchar(pattern)             
        match_seq <- substr(sequence, p, p + nchar(pattern) - 1)
        
        matches[[length(matches) + 1]] <- data.frame(
          Sequence_ID = seq_id,
          Strand      = "+",
          Pattern     = pattern,
          Start       = start0,
          End         = end0,
          Match       = match_seq,
          stringsAsFactors = FALSE
        )
      }
    }
    
    ## reverse（- chain）
    pos_minus <- gregexpr(revcomp, sequence, fixed = TRUE)[[1]]
    if (pos_minus[1] != -1) {
      for (p in pos_minus) {
        start0 <- p - 1
        end0   <- start0 + nchar(revcomp)
        match_seq <- substr(sequence, p, p + nchar(revcomp) - 1)
        
        matches[[length(matches) + 1]] <- data.frame(
          Sequence_ID = seq_id,
          Strand      = "-",
          Pattern     = revcomp,
          Start       = start0,
          End         = end0,
          Match       = match_seq,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

## generate result
if (length(matches) > 0) {
  match_df <- do.call(rbind, matches)
} else {
  match_df <- data.frame(
    Sequence_ID = character(0),
    Strand      = character(0),
    Pattern     = character(0),
    Start       = integer(0),
    End         = integer(0),
    Match       = character(0),
    stringsAsFactors = FALSE
  )
}

output_file <- "C:/Users/uqhgong1/OneDrive - The University of Queensland/Paper Data/Paper Data/Figure 1. Multi-Omics/B2 SINE/B2_SINE_match_results.xlsx"

write_xlsx(match_df, path = output_file)

print(output_file)
