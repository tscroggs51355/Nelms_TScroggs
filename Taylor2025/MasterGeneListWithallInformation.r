```r
############################################################
##
## TAYLOR'S MASTER GENE FILE
##
## V5-CENTERED B73 GENE MASTER
##
## Genome versions:
##   V3 = GRMZM...
##   V4 = Zm00001d...
##   V5 = Zm00001eb...
##
## Structure:
##   One row per V5 gene whenever a V5 ID exists.
##
##   Multiple V4 IDs are retained as an R list-column.
##   Multiple V3 IDs are retained as an R list-column.
##
##   If no V5 exists:
##       use the available V4 record.
##
##   Primary_ID priority:
##       V5 > V4 > V3
##
############################################################


############################################################
## 1. PACKAGES
############################################################

library(dplyr)
library(tidyr)


############################################################
## 2. WORKING DIRECTORY
############################################################

setwd(
  "C:/Users/taylo/Desktop/TF Project Master Doucments"
)


############################################################
## 3. HELPER FUNCTIONS
############################################################


## ---------------------------------------------------------
## Fix blank / NA column names
##
## Some of the annotation CSVs contain unnamed columns.
## dplyr will fail on data frames containing "" or NA names.
## ---------------------------------------------------------

fix_blank_colnames <- function(df) {
  
  nm <- names(df)
  
  blank <- is.na(nm) | nm == ""
  
  if (any(blank)) {
    
    nm[blank] <- paste0(
      "unnamed_",
      seq_len(sum(blank))
    )
  }
  
  names(df) <- make.unique(nm)
  
  df
}


## ---------------------------------------------------------
## Clean a vector
## ---------------------------------------------------------

clean_ids <- function(x) {
  
  x <- as.character(x)
  
  x <- trimws(x)
  
  x <- x[
    !is.na(x) &
    x != ""
  ]
  
  unique(x)
}


## ---------------------------------------------------------
## Flatten annotation values
##
## Works when the input contains vectors or list-columns.
## Removes NA / blank values and returns unique values.
## ---------------------------------------------------------

flatten_nonempty <- function(x) {
  
  y <- unlist(
    x,
    use.names = FALSE
  )
  
  y <- as.character(y)
  
  y <- y[
    !is.na(y) &
    trimws(y) != ""
  ]
  
  sort(
    unique(y)
  )
}


## ---------------------------------------------------------
## Collapse an R list-column for CSV output
##
## Example:
##
## c("A", "B", "C")
##
## becomes:
##
## "A; B; C"
## ---------------------------------------------------------

collapse_list <- function(x) {
  
  if (
    length(x) == 0 ||
    all(is.na(x))
  ) {
    
    return(NA_character_)
  }
  
  x <- as.character(x)
  
  x <- x[
    !is.na(x) &
    trimws(x) != ""
  ]
  
  if (length(x) == 0) {
    
    return(NA_character_)
  }
  
  paste(
    unique(x),
    collapse = "; "
  )
}


############################################################
## 4. READ V3 → V4 MAPPING
############################################################

B73v3_v4 <- read.delim(
  "B73v3_to_B73v4.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


B73v3_v4 <- fix_blank_colnames(
  B73v3_v4
)


############################################################
## CHECK V3 → V4 COLUMNS
############################################################

cat("\n==============================\n")
cat("V3 → V4 INPUT\n")
cat("==============================\n\n")

cat(
  "Columns:",
  paste(names(B73v3_v4), collapse = ", "),
  "\n\n"
)


############################################################
## 5. RENAME V3 → V4 COLUMNS
##
## Assumes the first two columns contain:
##
##   V3
##   V4
############################################################

names(B73v3_v4)[1:2] <- c(
  "V3_GRMZM",
  "V4_Zm00001d"
)


############################################################
## 6. EXPAND V3 → V4 MAPPING
############################################################

v3_v4_long <- B73v3_v4 %>%
  
  select(
    V3_GRMZM,
    V4_Zm00001d
  ) %>%
  
  separate_rows(
    V4_Zm00001d,
    sep = ","
  ) %>%
  
  mutate(
    V3_GRMZM = trimws(V3_GRMZM),
    V4_Zm00001d = trimws(V4_Zm00001d)
  ) %>%
  
  filter(
    !is.na(V3_GRMZM),
    V3_GRMZM != "",
    !is.na(V4_Zm00001d),
    V4_Zm00001d != ""
  ) %>%
  
  distinct()


############################################################
## QC V3 → V4
############################################################

cat(
  "V3 → V4 mapping rows:",
  nrow(v3_v4_long),
  "\n"
)

cat(
  "Unique V3 IDs:",
  n_distinct(v3_v4_long$V3_GRMZM),
  "\n"
)

cat(
  "Unique V4 IDs:",
  n_distinct(v3_v4_long$V4_Zm00001d),
  "\n\n"
)


############################################################
## 7. READ V5 → V4 MAPPING
############################################################

B73v5_v4 <- read.delim(
  "B73v5_to_B73v4.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


B73v5_v4 <- fix_blank_colnames(
  B73v5_v4
)


############################################################
## 8. RENAME V5 → V4 COLUMNS
############################################################

names(B73v5_v4)[1:2] <- c(
  "V5_Zm00001eb",
  "V4_Zm00001d"
)


############################################################
## 9. EXPAND V5 → V4 MAPPING
############################################################

v5_v4_long <- B73v5_v4 %>%
  
  select(
    V5_Zm00001eb,
    V4_Zm00001d
  ) %>%
  
  separate_rows(
    V4_Zm00001d,
    sep = ","
  ) %>%
  
  mutate(
    V5_Zm00001eb = trimws(V5_Zm00001eb),
    V4_Zm00001d = trimws(V4_Zm00001d)
  ) %>%
  
  filter(
    !is.na(V5_Zm00001eb),
    V5_Zm00001eb != "",
    !is.na(V4_Zm00001d),
    V4_Zm00001d != ""
  ) %>%
  
  distinct()


############################################################
## QC V5 → V4
############################################################

cat(
  "V5 → V4 mapping rows:",
  nrow(v5_v4_long),
  "\n"
)

cat(
  "Unique V5 IDs:",
  n_distinct(v5_v4_long$V5_Zm00001eb),
  "\n"
)

cat(
  "Unique V4 IDs:",
  n_distinct(v5_v4_long$V4_Zm00001d),
  "\n\n"
)


############################################################
## 10. BUILD V5 → V4 → V3 LONG MAPPING
############################################################

v5_v4_v3_long <- v5_v4_long %>%
  
  left_join(
    v3_v4_long,
    by = "V4_Zm00001d"
  ) %>%
  
  distinct()


############################################################
## QC FULL MAPPING
############################################################

cat("\n==============================\n")
cat("V5 → V4 → V3 MAPPING\n")
cat("==============================\n\n")

cat(
  "Mapping rows:",
  nrow(v5_v4_v3_long),
  "\n"
)

cat(
  "Unique V5:",
  n_distinct(v5_v4_v3_long$V5_Zm00001eb),
  "\n"
)

cat(
  "Unique V4:",
  n_distinct(v5_v4_v3_long$V4_Zm00001d),
  "\n"
)

cat(
  "Unique V3:",
  n_distinct(
    v5_v4_v3_long$V3_GRMZM[
      !is.na(v5_v4_v3_long$V3_GRMZM)
    ]
  ),
  "\n\n"
)


############################################################
## 11. CREATE V5 → V4 LIST LOOKUP
############################################################

v5_v4_lookup <- v5_v4_long %>%
  
  group_by(
    V5_Zm00001eb
  ) %>%
  
  summarise(
    
    V4_Zm00001d = list(
      sort(
        unique(V4_Zm00001d)
      )
    ),
    
    .groups = "drop"
  )


############################################################
## 12. CREATE V5 → V3 LIST LOOKUP
############################################################

v5_v3_lookup <- v5_v4_v3_long %>%
  
  filter(
    !is.na(V3_GRMZM),
    V3_GRMZM != ""
  ) %>%
  
  group_by(
    V5_Zm00001eb
  ) %>%
  
  summarise(
    
    V3_GRMZM = list(
      sort(
        unique(V3_GRMZM)
      )
    ),
    
    .groups = "drop"
  )


############################################################
## 13. BUILD V5 MASTER
############################################################

B73v5_v4_v3_master <- v5_v4_lookup %>%
  
  left_join(
    v5_v3_lookup,
    by = "V5_Zm00001eb"
  )


############################################################
## 14. ENSURE V3 LIST-COLUMN EXISTS FOR ALL V5 ROWS
############################################################

B73v5_v4_v3_master$V3_GRMZM <- lapply(
  
  B73v5_v4_v3_master$V3_GRMZM,
  
  function(x) {
    
    if (
      length(x) == 0 ||
      all(is.na(x))
    ) {
      
      character()
      
    } else {
      
      as.character(x)
    }
  }
)


############################################################
## 15. FIND V4 IDs WITH NO V5
##
## These records must be retained.
############################################################

v4_without_v5 <- v3_v4_long %>%
  
  anti_join(
    
    v5_v4_long %>%
      distinct(V4_Zm00001d),
    
    by = "V4_Zm00001d"
  )


############################################################
## QC V4-ONLY
############################################################

cat("\n==============================\n")
cat("V4-ONLY RECORDS\n")
cat("==============================\n\n")

cat(
  "V4-only mapping rows:",
  nrow(v4_without_v5),
  "\n"
)

cat(
  "Unique V4-only IDs:",
  n_distinct(v4_without_v5$V4_Zm00001d),
  "\n"
)


############################################################
## 16. BUILD V4-ONLY MASTER
############################################################

v4_only_master <- v4_without_v5 %>%
  
  group_by(
    V4_Zm00001d
  ) %>%
  
  summarise(
    
    ## No V5 exists
    V5_Zm00001eb = NA_character_,
    
    ## V4 is a LIST-COLUMN
    V4_Zm00001d = list(
      sort(
        unique(V4_Zm00001d)
      )
    ),
    
    ## All associated V3 IDs
    V3_GRMZM = list(
      sort(
        unique(V3_GRMZM)
      )
    ),
    
    .groups = "drop"
  )


############################################################
## 17. READ V5 GENE ANNOTATION
############################################################

Zm_v5 <- read.csv(
  "Zm00001eb.1.fulldata.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


Zm_v5 <- fix_blank_colnames(
  Zm_v5
)


############################################################
## CHECK V5 ANNOTATION COLUMNS
############################################################

cat("\n==============================\n")
cat("V5 ANNOTATION\n")
cat("==============================\n\n")

cat(
  "Required columns present:\n"
)

cat(
  "v5_geneID:",
  "v5_geneID" %in% names(Zm_v5),
  "\n"
)

cat(
  "GeneName:",
  "GeneName" %in% names(Zm_v5),
  "\n"
)

cat(
  "LongerFormat:",
  "LongerFormat" %in% names(Zm_v5),
  "\n\n"
)


############################################################
## 18. BUILD V5 ANNOTATION LOOKUP
############################################################

v5_annotation <- Zm_v5 %>%
  
  select(
    v5_geneID,
    GeneName,
    LongerFormat
  ) %>%
  
  mutate(
    V5_Zm00001eb = trimws(
      as.character(v5_geneID)
    ),
    
    GeneName = trimws(
      as.character(GeneName)
    ),
    
    LongerFormat = trimws(
      as.character(LongerFormat)
    )
  ) %>%
  
  filter(
    !is.na(V5_Zm00001eb),
    V5_Zm00001eb != ""
  ) %>%
  
  group_by(
    V5_Zm00001eb
  ) %>%
  
  summarise(
    
    GeneName = list(
      flatten_nonempty(GeneName)
    ),
    
    LongerFormat = list(
      flatten_nonempty(LongerFormat)
    ),
    
    .groups = "drop"
  )


############################################################
## 19. ADD V5 ANNOTATION
############################################################

B73v5_v4_v3_master <- B73v5_v4_v3_master %>%
  
  left_join(
    v5_annotation,
    by = "V5_Zm00001eb"
  )


############################################################
## 20. MAKE V5 ANNOTATION LISTS CLEAN
############################################################

B73v5_v4_v3_master$GeneName <- lapply(
  
  B73v5_v4_v3_master$GeneName,
  
  function(x) {
    
    if (
      length(x) == 0 ||
      all(is.na(x))
    ) {
      character()
    } else {
      as.character(x)
    }
  }
)


B73v5_v4_v3_master$LongerFormat <- lapply(
  
  B73v5_v4_v3_master$LongerFormat,
  
  function(x) {
    
    if (
      length(x) == 0 ||
      all(is.na(x))
    ) {
      character()
    } else {
      as.character(x)
    }
  }
)


############################################################
## 21. READ TF ANNOTATION
############################################################

Zma_TF <- read.delim(
  "Zma_TF_list.txt.gz",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


Zma_TF <- fix_blank_colnames(
  Zma_TF
)


############################################################
## CHECK TF COLUMNS
############################################################

cat("\n==============================\n")
cat("TF ANNOTATION\n")
cat("==============================\n\n")

cat(
  "Columns:",
  paste(names(Zma_TF), collapse = ", "),
  "\n\n"
)


############################################################
## 22. BUILD TF LOOKUP
############################################################

tf_lookup <- Zma_TF %>%
  
  select(
    TF_ID,
    Gene_ID,
    Family
  ) %>%
  
  mutate(
    
    V3_GRMZM = trimws(
      as.character(Gene_ID)
    ),
    
    TF_ID = trimws(
      as.character(TF_ID)
    ),
    
    Family = trimws(
      as.character(Family)
    )
  ) %>%
  
  filter(
    !is.na(V3_GRMZM),
    V3_GRMZM != ""
  ) %>%
  
  group_by(
    V3_GRMZM
  ) %>%
  
  summarise(
    
    TF_ID = list(
      flatten_nonempty(TF_ID)
    ),
    
    Family = list(
      flatten_nonempty(Family)
    ),
    
    .groups = "drop"
  )


############################################################
## 23. MAP TF ANNOTATION TO V5 THROUGH V3
############################################################

v5_tf_long <- v5_v4_v3_long %>%
  
  filter(
    !is.na(V3_GRMZM),
    V3_GRMZM != ""
  ) %>%
  
  left_join(
    tf_lookup,
    by = "V3_GRMZM"
  )


############################################################
## 24. BUILD V5 TF LOOKUP
############################################################

v5_tf_lookup <- v5_tf_long %>%
  
  group_by(
    V5_Zm00001eb
  ) %>%
  
  summarise(
    
    TF_ID = list(
      flatten_nonempty(TF_ID)
    ),
    
    Family = list(
      flatten_nonempty(Family)
    ),
    
    .groups = "drop"
  )


############################################################
## 25. ADD TF ANNOTATION TO V5 MASTER
############################################################

B73v5_v4_v3_master <- B73v5_v4_v3_master %>%
  
  left_join(
    v5_tf_lookup,
    by = "V5_Zm00001eb"
  )


############################################################
## 26. CLEAN TF LIST-COLUMNS
############################################################

B73v5_v4_v3_master$TF_ID <- lapply(
  
  B73v5_v4_v3_master$TF_ID,
  
  function(x) {
    
    if (
      length(x) == 0 ||
      all(is.na(x))
    ) {
      character()
    } else {
      as.character(x)
    }
  }
)


B73v5_v4_v3_master$Family <- lapply(
  
  B73v5_v4_v3_master$Family,
  
  function(x) {
    
    if (
      length(x) == 0 ||
      all(is.na(x))
    ) {
      character()
    } else {
      as.character(x)
    }
  }
)


############################################################
## 27. CREATE TF BOOLEAN
############################################################

B73v5_v4_v3_master$TF <- lengths(
  B73v5_v4_v3_master$TF_ID
) > 0


############################################################
## 28. READ TFOME
############################################################

TFome <- read.csv(
  "Maize_TFome_Bulk_data _ corrected_BDN.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


TFome <- fix_blank_colnames(
  TFome
)


############################################################
## CHECK TFOME COLUMNS
############################################################

cat("\n==============================\n")
cat("TFOME\n")
cat("==============================\n\n")

cat(
  "Gene model column:",
  "Gene model" %in% names(TFome),
  "\n"
)

cat(
  "Stock number column:",
  "Stock number" %in% names(TFome),
  "\n\n"
)


############################################################
## 29. BUILD TFOME STOCK LOOKUP
############################################################

tfome_stock <- TFome %>%
  
  select(
    `Gene model`,
    `Stock number`
  ) %>%
  
  mutate(
    
    V3_GRMZM = trimws(
      as.character(`Gene model`)
    ),
    
    Stock.number = trimws(
      as.character(`Stock number`)
    )
  ) %>%
  
  filter(
    !is.na(V3_GRMZM),
    V3_GRMZM != ""
  ) %>%
  
  group_by(
    V3_GRMZM
  ) %>%
  
  summarise(
    
    Stock.number = list(
      flatten_nonempty(Stock.number)
    ),
    
    .groups = "drop"
  )


############################################################
## 30. MAP TFOME STOCK NUMBERS TO V5
############################################################

v5_stock_long <- v5_v4_v3_long %>%
  
  filter(
    !is.na(V3_GRMZM),
    V3_GRMZM != ""
  ) %>%
  
  left_join(
    tfome_stock,
    by = "V3_GRMZM"
  )


############################################################
## 31. BUILD V5 STOCK LOOKUP
############################################################

v5_stock_lookup <- v5_stock_long %>%
  
  group_by(
    V5_Zm00001eb
  ) %>%
  
  summarise(
    
    Stock.number = list(
      flatten_nonempty(Stock.number)
    ),
    
    .groups = "drop"
  )


############################################################
## 32. ADD STOCK NUMBERS TO V5 MASTER
############################################################

B73v5_v4_v3_master <- B73v5_v4_v3_master %>%
  
  left_join(
    v5_stock_lookup,
    by = "V5_Zm00001eb"
  )


############################################################
## 33. CLEAN STOCK LIST-COLUMN
############################################################

B73v5_v4_v3_master$Stock.number <- lapply(
  
  B73v5_v4_v3_master$Stock.number,
  
  function(x) {
    
    if (
      length(x) == 0 ||
      all(is.na(x))
    ) {
      character()
    } else {
      as.character(x)
    }
  }
)


############################################################
## 34. ADD TF / STOCK ANNOTATION TO V4-ONLY RECORDS
############################################################

v4_only_master <- v4_only_master %>%
  
  rowwise() %>%
  
  mutate(
    
    ## TF IDs
    TF_ID = list(
      
      flatten_nonempty(
        
        tf_lookup$TF_ID[
          tf_lookup$V3_GRMZM %in% V3_GRMZM
        ]
      )
    ),
    
    ## TF families
    Family = list(
      
      flatten_nonempty(
        
        tf_lookup$Family[
          tf_lookup$V3_GRMZM %in% V3_GRMZM
        ]
      )
    ),
    
    ## TF status
    TF = length(
      
      flatten_nonempty(
        
        tf_lookup$TF_ID[
          tf_lookup$V3_GRMZM %in% V3_GRMZM
        ]
      )
    ) > 0,
    
    ## TFome stock numbers
    Stock.number = list(
      
      flatten_nonempty(
        
        tfome_stock$Stock.number[
          tfome_stock$V3_GRMZM %in% V3_GRMZM
        ]
      )
    ),
    
    ## No V5 annotation exists
    GeneName = list(
      character()
    ),
    
    LongerFormat = list(
      character()
    )
  ) %>%
  
  ungroup()


############################################################
## 35. MAKE SURE V4-ONLY COLUMNS MATCH V5 MASTER
############################################################

v4_only_master <- v4_only_master %>%
  
  select(
    V5_Zm00001eb,
    V4_Zm00001d,
    V3_GRMZM,
    TF_ID,
    Family,
    TF,
    GeneName,
    LongerFormat,
    Stock.number
  )


############################################################
## 36. ENSURE ALL LIST-COLUMNS ARE ACTUALLY LISTS
############################################################

list_columns <- c(
  "V4_Zm00001d",
  "V3_GRMZM",
  "TF_ID",
  "Family",
  "GeneName",
  "LongerFormat",
  "Stock.number"
)


for (col in list_columns) {
  
  B73v5_v4_v3_master[[col]] <- lapply(
    
    B73v5_v4_v3_master[[col]],
    
    function(x) {
      
      if (
        length(x) == 0 ||
        all(is.na(x))
      ) {
        character()
      } else {
        as.character(x)
      }
    }
  )
  
  
  v4_only_master[[col]] <- lapply(
    
    v4_only_master[[col]],
    
    function(x) {
      
      if (
        length(x) == 0 ||
        all(is.na(x))
      ) {
        character()
      } else {
        as.character(x)
      }
    }
  )
}


############################################################
## 37. COMBINE V5 AND V4-ONLY RECORDS
##
## At this point both objects have identical list-column
## structures, so bind_rows() should work cleanly.
############################################################

B73v5_v4_v3_master <- bind_rows(
  
  B73v5_v4_v3_master,
  
  v4_only_master
)


############################################################
## 38. PRIMARY ID
##
## Priority:
##
##   1. V5
##   2. V4
##   3. V3
##
## This does NOT overwrite genome-specific IDs.
############################################################

B73v5_v4_v3_master <- B73v5_v4_v3_master %>%
  
  rowwise() %>%
  
  mutate(
    
    Primary_ID = {
      
      ## ---------------------------------------------------
      ## V5 available
      ## ---------------------------------------------------
      
      if (
        !is.na(V5_Zm00001eb) &&
        V5_Zm00001eb != ""
      ) {
        
        V5_Zm00001eb
        
      } else {
        
        ## -------------------------------------------------
        ## V4 available
        ## -------------------------------------------------
        
        v4_ids <- V4_Zm00001d[
          !is.na(V4_Zm00001d) &
          V4_Zm00001d != ""
        ]
        
        
        if (length(v4_ids) > 0) {
          
          v4_ids[[1]]
          
        } else {
          
          ## -----------------------------------------------
          ## V3 available
          ## -----------------------------------------------
          
          v3_ids <- V3_GRMZM[
            !is.na(V3_GRMZM) &
            V3_GRMZM != ""
          ]
          
          
          if (length(v3_ids) > 0) {
            
            v3_ids[[1]]
            
          } else {
            
            NA_character_
          }
        }
      }
    }
  ) %>%
  
  ungroup()


############################################################
## 39. FINAL COLUMN ORDER
############################################################

B73v5_v4_v3_master <- B73v5_v4_v3_master %>%
  
  select(
    Primary_ID,
    V5_Zm00001eb,
    V4_Zm00001d,
    V3_GRMZM,
    TF_ID,
    Family,
    TF,
    GeneName,
    LongerFormat,
    Stock.number
  )


############################################################
## 40. FINAL MASTER QC
############################################################

cat("\n\n")
cat("====================================================\n")
cat("              FINAL MASTER FILE QC\n")
cat("====================================================\n\n")


cat(
  "Total rows:",
  nrow(B73v5_v4_v3_master),
  "\n"
)


cat(
  "Rows with V5:",
  sum(
    !is.na(
      B73v5_v4_v3_master$V5_Zm00001eb
    )
  ),
  "\n"
)


cat(
  "Rows without V5:",
  sum(
    is.na(
      B73v5_v4_v3_master$V5_Zm00001eb
    )
  ),
  "\n"
)


############################################################
## UNIQUE V5
############################################################

unique_v5 <- unique(
  
  B73v5_v4_v3_master$V5_Zm00001eb[
    
    !is.na(
      B73v5_v4_v3_master$V5_Zm00001eb
    )
  ]
)


cat(
  "Unique V5 IDs:",
  length(unique_v5),
  "\n"
)


############################################################
## UNIQUE V4
############################################################

unique_v4 <- unique(
  
  unlist(
    
    B73v5_v4_v3_master$V4_Zm00001d,
    
    use.names = FALSE
  )
)


unique_v4 <- unique_v4[
  !is.na(unique_v4) &
  unique_v4 != ""
]


cat(
  "Unique V4 IDs:",
  length(unique_v4),
  "\n"
)


############################################################
## UNIQUE V3
############################################################

unique_v3 <- unique(
  
  unlist(
    
    B73v5_v4_v3_master$V3_GRMZM,
    
    use.names = FALSE
  )
)


unique_v3 <- unique_v3[
  !is.na(unique_v3) &
  unique_v3 != ""
]


cat(
  "Unique V3 IDs:",
  length(unique_v3),
  "\n"
)


############################################################
## MULTIPLE V4s
############################################################

cat(
  "Rows with multiple V4 IDs:",
  sum(
    lengths(
      B73v5_v4_v3_master$V4_Zm00001d
    ) > 1
  ),
  "\n"
)


############################################################
## MULTIPLE V3s
############################################################

cat(
  "Rows with multiple V3 IDs:",
  sum(
    lengths(
      B73v5_v4_v3_master$V3_GRMZM
    ) > 1
  ),
  "\n"
)


############################################################
## TF COUNT
############################################################

cat(
  "TF rows:",
  sum(
    B73v5_v4_v3_master$TF
  ),
  "\n"
)


############################################################
## STOCK NUMBER COUNT
############################################################

cat(
  "Rows with Stock.number:",
  sum(
    lengths(
      B73v5_v4_v3_master$Stock.number
    ) > 0
  ),
  "\n"
)


############################################################
## 41. DUPLICATE V5 CHECK
##
## There should be exactly one row per V5 ID.
############################################################

duplicate_v5 <- B73v5_v4_v3_master %>%
  
  filter(
    !is.na(V5_Zm00001eb)
  ) %>%
  
  count(
    V5_Zm00001eb
  ) %>%
  
  filter(
    n > 1
  )


cat(
  "Duplicate V5 IDs:",
  nrow(duplicate_v5),
  "\n"
)


if (
  nrow(duplicate_v5) == 0
) {
  
  cat(
    "PASS: exactly one row per V5 ID.\n"
  )
  
} else {
  
  cat(
    "WARNING: duplicate V5 IDs detected.\n"
  )
  
  print(
    duplicate_v5
  )
}


############################################################
## 42. LIST-COLUMN CHECK
############################################################

cat("\n")
cat("====================================================\n")
cat("              LIST-COLUMN CHECK\n")
cat("====================================================\n\n")


for (col in list_columns) {
  
  cat(
    col,
    ":",
    is.list(
      B73v5_v4_v3_master[[col]]
    ),
    "\n"
  )
}


############################################################
## 43. CHECK V4-ONLY ANNOTATIONS
############################################################

v4_only_final <- B73v5_v4_v3_master %>%
  
  filter(
    is.na(V5_Zm00001eb)
  )


cat("\n")
cat("====================================================\n")
cat("              V4-ONLY ANNOTATION QC\n")
cat("====================================================\n\n")


cat(
  "V4-only rows:",
  nrow(v4_only_final),
  "\n"
)


cat(
  "V4-only TF rows:",
  sum(
    v4_only_final$TF
  ),
  "\n"
)


cat(
  "V4-only rows with Stock.number:",
  sum(
    lengths(
      v4_only_final$Stock.number
    ) > 0
  ),
  "\n"
)


############################################################
## 44. SHOW EXAMPLE RECORDS
############################################################

cat("\n")
cat("====================================================\n")
cat("              EXAMPLE MASTER RECORDS\n")
cat("====================================================\n\n")


B73v5_v4_v3_master %>%
  
  select(
    Primary_ID,
    V5_Zm00001eb,
    V4_Zm00001d,
    V3_GRMZM,
    TF_ID,
    Family,
    TF,
    GeneName,
    Stock.number
  ) %>%
  
  head(10) %>%
  
  print()


############################################################
## 45. SAVE RDS
##
## RDS preserves the TRUE R list-columns.
############################################################

saveRDS(
  
  B73v5_v4_v3_master,
  
  "B73v5_v4_v3_master.rds"
)


############################################################
## 46. CREATE CSV VERSION
##
## Convert list-columns to semicolon-separated text.
############################################################

B73v5_v4_v3_master_csv <- B73v5_v4_v3_master %>%
  
  mutate(
    
    V4_Zm00001d = vapply(
      V4_Zm00001d,
      collapse_list,
      character(1)
    ),
    
    V3_GRMZM = vapply(
      V3_GRMZM,
      collapse_list,
      character(1)
    ),
    
    TF_ID = vapply(
      TF_ID,
      collapse_list,
      character(1)
    ),
    
    Family = vapply(
      Family,
      collapse_list,
      character(1)
    ),
    
    GeneName = vapply(
      GeneName,
      collapse_list,
      character(1)
    ),
    
    LongerFormat = vapply(
      LongerFormat,
      collapse_list,
      character(1)
    ),
    
    Stock.number = vapply(
      Stock.number,
      collapse_list,
      character(1)
    )
  )


############################################################
## 47. SAVE CSV
############################################################

write.csv(
  
  B73v5_v4_v3_master_csv,
  
  "B73v5_v4_v3_master.csv",
  
  row.names = FALSE,
  
  na = ""
)


############################################################
## 48. FINAL MESSAGE
############################################################

cat("\n\n")
cat("====================================================\n")
cat("             MASTER GENE FILE COMPLETE\n")
cat("====================================================\n\n")

cat(
  "RDS saved as:\n",
  "  B73v5_v4_v3_master.rds\n\n"
)

cat(
  "CSV saved as:\n",
  "  B73v5_v4_v3_master.csv\n\n"
)

cat(
  "The RDS preserves all list-columns.\n"
)

cat(
  "The CSV converts list-columns to semicolon-separated text.\n"
)

cat("\n====================================================\n\n")
```
B73v5_v4_v3_master_csv %>%
  filter(
    !grepl("^Zm00001eb", Primary_ID)
  ) %>%
  select(
    Primary_ID,
    V5_Zm00001eb,
    V4_Zm00001d,
    V3_GRMZM
  )